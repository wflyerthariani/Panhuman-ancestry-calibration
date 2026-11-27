"""Label sources, harmonised onto one key: (chrom, pos, ref, alt) (brief §6.4).

Each source is read once and cached as one Parquet file per chromosome under
``<out>/cache/labels/<source>/<signature>/``. The signature changes when the input file
(size, mtime) or the source's config changes, so a cache is never stale.

Chromosome names are normalised to ``chr``-prefixed (A-018): ``22`` → ``chr22``,
``MT``/``M`` → ``chrM``. The variant key is a 64-bit hash of (pos, ref, alt); chromosome is
the partition, not part of the key.

ClinVar is evaluation-only (§2.2). Its cache lives under the output directory, and every
write goes through the training-path guard.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import re
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterator

import numpy as np
import pandas as pd

from .. import guards
from ..config import Config, LabelSource
from . import columns
from .fasta import Fasta

CACHE_VERSION = 2


# --------------------------------------------------------------------------------------------
# keys and naming
# --------------------------------------------------------------------------------------------


def normalize_chrom(c: str) -> str:
    c = str(c).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.upper() in ("M", "MT"):
        return "chrM"
    return "chr" + (c.upper() if c.upper() in ("X", "Y") else c)


def variant_keys(pos, ref, alt) -> np.ndarray:
    """64-bit key of (pos, ref, alt). Deterministic across runs and machines (fixed hash key)."""
    df = pd.DataFrame(
        {
            "pos": np.asarray(pos, dtype=np.int64),
            "ref": np.asarray(ref, dtype=object),
            "alt": np.asarray(alt, dtype=object),
        }
    )
    return pd.util.hash_pandas_object(df, index=False).to_numpy(dtype=np.uint64)


# --------------------------------------------------------------------------------------------
# source status
# --------------------------------------------------------------------------------------------


@dataclass
class SourceStatus:
    name: str
    kind: str
    path: str | None
    status: str  # green | amber | red
    message: str
    eval_only: bool = False
    rows_read: int = 0
    rows_kept: int = 0
    class_counts: dict[str, int] = field(default_factory=dict)
    chrom_naming: str = ""
    ref_check: str = ""
    cache: str | None = None
    chromosomes: list[str] = field(default_factory=list)

    def row(self) -> dict[str, object]:
        return {
            "source": self.name,
            "kind": self.kind,
            "eval_only": self.eval_only,
            "status": self.status,
            "rows_read": self.rows_read,
            "rows_kept": self.rows_kept,
            "class_counts": "; ".join(f"{k}={v}" for k, v in sorted(self.class_counts.items())),
            "chrom_naming": self.chrom_naming,
            "ref_check": self.ref_check,
            "chromosomes": len(self.chromosomes),
            "message": self.message,
            "path": self.path or "",
        }


def signature(src: LabelSource) -> str:
    st = os.stat(src.path) if src.path and os.path.exists(src.path) else None
    payload = {
        "v": CACHE_VERSION,
        "src": {k: v for k, v in src.__dict__.items()},
        "size": st.st_size if st else None,
        "mtime": int(st.st_mtime) if st else None,
    }
    if src.uniprot_map and os.path.exists(src.uniprot_map):
        m = os.stat(src.uniprot_map)
        payload["map"] = [m.st_size, int(m.st_mtime)]
    return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()[:16]


def cache_path(cfg: Config, src: LabelSource) -> Path:
    return Path(cfg.out_dir) / "cache" / "labels" / src.name / signature(src)


# --------------------------------------------------------------------------------------------
# readers: each yields DataFrames with columns chrom, pos, ref, alt, score, cls
# --------------------------------------------------------------------------------------------


def _open_text(path: str) -> io.TextIOBase:
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _compression(path: str) -> str | None:
    """Compression by magic bytes, not extension: the server's label files have no extension."""
    with open(path, "rb") as fh:
        return "gzip" if fh.read(2) == b"\x1f\x8b" else None


def _header_skip(path: str, header_prefix: str = "#CHROM") -> int:
    """Number of comment lines before the header line (AlphaMissense has a licence preamble)."""
    n = 0
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(header_prefix) or not line.startswith("#"):
                return n
            n += 1
    return n


def read_alphamissense(src: LabelSource, chunksize: int = 2_000_000) -> Iterator[pd.DataFrame]:
    skip = _header_skip(src.path)  # type: ignore[arg-type]
    with _open_text(src.path) as fh:  # type: ignore[arg-type]
        head = None
        for _ in range(skip):
            fh.readline()
        head = fh.readline().rstrip("\n").split("\t")
    res = columns.resolve(head, columns.ALPHAMISSENSE_COLUMNS, src.columns, required={"chrom", "pos", "ref", "alt"}, source=f"{src.name} {src.path}")
    use = [res.mapping[k] for k in ("chrom", "pos", "ref", "alt", "score", "class") if k in res.mapping]
    reader = pd.read_csv(
        src.path,
        sep="\t",
        skiprows=skip,
        usecols=use,
        compression=_compression(src.path),
        dtype={res.mapping["chrom"]: str, res.mapping["ref"]: str, res.mapping["alt"]: str},
        chunksize=chunksize,
        low_memory=False,
    )
    for chunk in reader:
        yield pd.DataFrame(
            {
                "chrom": chunk[res.mapping["chrom"]].to_numpy(),
                "pos": chunk[res.mapping["pos"]].to_numpy(dtype=np.int64),
                "ref": chunk[res.mapping["ref"]].to_numpy(),
                "alt": chunk[res.mapping["alt"]].to_numpy(),
                "score": chunk[res.mapping["score"]].to_numpy(dtype=np.float32) if "score" in res.mapping else np.nan,
                "cls": chunk[res.mapping["class"]].astype(str).to_numpy() if "class" in res.mapping else "",
            }
        )


_INFO_RE = {k: re.compile(rf"(?:^|;){k}=([^;]*)") for k in ("CLNSIG", "MC")}


def read_clinvar(src: LabelSource, chunk_rows: int = 500_000) -> Iterator[pd.DataFrame]:
    """ClinVar VCF → rows whose CLNSIG is one of the configured classes.

    Parsed in Python so that ClinVar never depends on an index or on bcftools. Records with
    ALT '.' and multi-allelic ALTs are dropped (ClinVar's VCF is one allele per record).
    """
    keep = set(src.damaging_classes) | set(src.benign_classes)
    rows: dict[str, list] = {k: [] for k in ("chrom", "pos", "ref", "alt", "cls")}
    with _open_text(src.path) as fh:  # type: ignore[arg-type]
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t", 8)
            if len(parts) < 8:
                continue
            alt = parts[4]
            if alt in (".", "") or "," in alt:
                continue
            info = parts[7]
            m = _INFO_RE["CLNSIG"].search(info)
            if not m or m.group(1) not in keep:
                continue
            if src.consequence_filter:
                mc = _INFO_RE["MC"].search(info)
                if not mc or src.consequence_filter not in mc.group(1):
                    continue
            rows["chrom"].append(parts[0])
            rows["pos"].append(int(parts[1]))
            rows["ref"].append(parts[3])
            rows["alt"].append(alt)
            rows["cls"].append(m.group(1))
            if len(rows["pos"]) >= chunk_rows:
                yield _frame(rows)
                rows = {k: [] for k in rows}
    if rows["pos"]:
        yield _frame(rows)


_BASES = pd.CategoricalDtype(["A", "C", "G", "T", "N"])


def _compact_alleles(col: pd.Series) -> pd.Series:
    """Uppercase alleles; single-base alleles become a fixed categorical (71M AlphaMissense rows)."""
    up = col.astype(str).str.upper()
    if up.str.len().eq(1).all() and up.isin(_BASES.categories).all():
        return up.astype(_BASES)
    return up


def _frame(rows: dict[str, list]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df["pos"] = df["pos"].astype(np.int64)
    df["score"] = np.float32(np.nan)
    return df[["chrom", "pos", "ref", "alt", "score", "cls"]]


def read_table_source(src: LabelSource, chunksize: int = 1_000_000) -> Iterator[pd.DataFrame]:
    sep = "," if str(src.path).lower().endswith((".csv", ".csv.gz")) else "\t"
    with _open_text(src.path) as fh:  # type: ignore[arg-type]
        head = fh.readline().rstrip("\n").split(sep)
    res = columns.resolve(head, columns.TABLE_LABEL_COLUMNS, src.columns, required={"chrom", "pos", "ref", "alt"}, source=f"{src.name} {src.path}")
    for chunk in pd.read_csv(src.path, sep=sep, dtype=str, chunksize=chunksize, keep_default_na=False, compression=_compression(src.path)):
        yield pd.DataFrame(
            {
                "chrom": chunk[res.mapping["chrom"]].to_numpy(),
                "pos": pd.to_numeric(chunk[res.mapping["pos"]]).to_numpy(dtype=np.int64),
                "ref": chunk[res.mapping["ref"]].to_numpy(),
                "alt": chunk[res.mapping["alt"]].to_numpy(),
                "score": pd.to_numeric(chunk[res.mapping["score"]], errors="coerce").to_numpy(dtype=np.float32)
                if "score" in res.mapping
                else np.float32(np.nan),
                "cls": chunk[res.mapping["class"]].astype(str).to_numpy() if "class" in res.mapping else "",
            }
        )


class SkipSource(Exception):
    """A source that cannot be used as configured; the run continues without it (A-019)."""


def read_proteingym(src: LabelSource, am: LabelSource | None) -> Iterator[pd.DataFrame]:
    """ProteinGym DMS substitutions placed on GRCh38 through AlphaMissense's protein index.

    ProteinGym names proteins by UniProt *entry name* (``PAI1_HUMAN``) and has no genomic
    coordinates; AlphaMissense lists, per GRCh38 SNV, the UniProt *accession* and the protein
    change. Joining the two needs an entry-name → accession table (``uniprot_map``), which is
    not distributed with either file and cannot be fetched at run time (no network, §2.4).
    """
    if not src.uniprot_map:
        raise SkipSource(
            "ProteinGym has protein-level variants only; placing them on GRCh38 needs labels.proteingym.uniprot_map "
            "(entry name -> UniProt accession TSV), which is not configured"
        )
    if am is None or not am.path or not os.path.exists(am.path):
        raise SkipSource("ProteinGym mapping needs the AlphaMissense file (protein -> genome index)")
    mp = pd.read_csv(src.uniprot_map, sep="\t" if not src.uniprot_map.endswith(".csv") else ",", dtype=str)
    res = columns.resolve(list(mp.columns), columns.UNIPROT_MAP_COLUMNS, {}, source=f"{src.name} uniprot_map")
    to_acc = dict(zip(mp[res.mapping["entry_name"]], mp[res.mapping["accession"]]))
    recs = []
    with zipfile.ZipFile(src.path) as z:  # type: ignore[arg-type]
        for name in sorted(n for n in z.namelist() if n.endswith(".csv")):
            base = Path(name).name
            m = re.match(r"([A-Z0-9]+_HUMAN)_", base)
            if not m or m.group(1) not in to_acc:
                continue
            df = pd.read_csv(z.open(name), dtype={"mutant": str})
            r = columns.resolve(list(df.columns), columns.PROTEINGYM_COLUMNS, src.columns, required={"mutant"}, source=f"{src.name} {base}")
            df = df[~df[r.mapping["mutant"]].str.contains(":", na=True)]
            recs.append(
                pd.DataFrame(
                    {
                        "accession": to_acc[m.group(1)],
                        "protein_variant": df[r.mapping["mutant"]].to_numpy(),
                        "score": pd.to_numeric(df[r.mapping["score"]], errors="coerce").to_numpy() if "score" in r.mapping else np.nan,
                        "cls": df[r.mapping["class"]].astype(str).to_numpy() if "class" in r.mapping else "",
                        "assay": base,
                    }
                )
            )
    if not recs:
        raise SkipSource("no human ProteinGym assay matched an entry in uniprot_map")
    pg = pd.concat(recs, ignore_index=True)
    pg = pg.sort_values(["accession", "protein_variant", "assay"], kind="stable").drop_duplicates(["accession", "protein_variant"], keep="first")
    accs = set(pg["accession"])
    skip = _header_skip(am.path)
    am_cols = None
    with _open_text(am.path) as fh:
        for _ in range(skip):
            fh.readline()
        am_cols = fh.readline().rstrip("\n").split("\t")
    ar = columns.resolve(am_cols, columns.ALPHAMISSENSE_COLUMNS, am.columns, required={"chrom", "pos", "ref", "alt", "uniprot_id", "protein_variant"}, source="alphamissense")
    use = [ar.mapping[k] for k in ("chrom", "pos", "ref", "alt", "uniprot_id", "protein_variant")]
    for chunk in pd.read_csv(am.path, sep="\t", skiprows=skip, usecols=use, dtype=str, chunksize=2_000_000, compression=_compression(am.path)):
        chunk = chunk[chunk[ar.mapping["uniprot_id"]].isin(accs)]
        if chunk.empty:
            continue
        j = chunk.merge(pg, left_on=[ar.mapping["uniprot_id"], ar.mapping["protein_variant"]], right_on=["accession", "protein_variant"])
        if j.empty:
            continue
        yield pd.DataFrame(
            {
                "chrom": j[ar.mapping["chrom"]].to_numpy(),
                "pos": j[ar.mapping["pos"]].astype(np.int64).to_numpy(),
                "ref": j[ar.mapping["ref"]].to_numpy(),
                "alt": j[ar.mapping["alt"]].to_numpy(),
                "score": j["score"].astype(np.float32).to_numpy(),
                "cls": j["cls"].to_numpy(),
            }
        )


def check_mavedb(src: LabelSource) -> None:
    """The MaveDB file on disk is a score-set listing; variant scores are separate per-set CSVs."""
    with _open_text(src.path) as fh:  # type: ignore[arg-type]
        head = fh.read(4096)
    if head.lstrip().startswith("{") or head.lstrip().startswith("["):
        try:
            with _open_text(src.path) as fh:  # type: ignore[arg-type]
                data = json.load(fh)
        except json.JSONDecodeError:
            data = None
        n = len(data.get("scoreSets", [])) if isinstance(data, dict) else None
        raise SkipSource(
            f"MaveDB file is a JSON metadata listing ({n} score sets) with no variant-level scores and no GRCh38 "
            "coordinates; provide a harmonised variant table (kind: table) to use MaveDB"
        )
    raise SkipSource("MaveDB file format not recognised; provide a harmonised variant table (kind: table)")


READERS: dict[str, Callable] = {
    "alphamissense": read_alphamissense,
    "clinvar": read_clinvar,
    "table": read_table_source,
}


# --------------------------------------------------------------------------------------------
# build / load
# --------------------------------------------------------------------------------------------


def _ref_check(frames: dict[str, pd.DataFrame], fasta_path: str | None, rng_seed: int, n: int = 2000) -> tuple[str, float | None]:
    """Fraction of a deterministic sample of label variants whose REF matches the reference."""
    if not fasta_path or not os.path.exists(fasta_path) or not os.path.exists(fasta_path + ".fai"):
        return "not checked (no reference FASTA)", None
    try:
        fa = Fasta(fasta_path)
    except (OSError, ValueError) as e:
        return f"not checked ({e})", None
    rng = np.random.default_rng(rng_seed)
    total = sum(len(f) for f in frames.values())
    if total == 0:
        return "no rows", None
    ok = tested = 0
    contigs = fa.contigs()
    with fa:
        for chrom, df in sorted(frames.items()):
            if chrom not in contigs:
                continue
            k = max(1, int(round(n * len(df) / total)))
            idx = rng.choice(len(df), size=min(k, len(df)), replace=False)
            for pos, ref in zip(df["pos"].to_numpy()[idx], df["ref"].to_numpy()[idx]):
                tested += 1
                ok += fa.fetch(chrom, int(pos), len(ref)) == str(ref).upper()
    if tested == 0:
        return "no label chromosome is in the reference", 0.0
    frac = ok / tested
    return f"{ok}/{tested} REF alleles match the reference ({frac:.1%})", frac


def build_source(cfg: Config, src: LabelSource, chromosomes: list[str], force: bool = False) -> SourceStatus:
    st = SourceStatus(src.name, src.kind, src.path, "green", "", eval_only=src.eval_only or src.kind == "clinvar")
    if not src.enabled:
        st.status, st.message = "amber", "disabled in config"
        return st
    if not src.path:
        st.status, st.message = "amber", f"no path configured; source skipped (A-019){'. ' + src.note if src.note else ''}"
        return st
    ex = cfg.excluded_by(src.path)
    if ex is not None:
        st.status, st.message = "amber", f"path belongs to excluded data {ex.name!r}; not read (A-022)"
        return st
    if not os.path.exists(src.path):
        st.status, st.message = "amber", f"file not found: {src.path}; source skipped (A-019)"
        return st
    out = cache_path(cfg, src)
    done = out / "summary.json"
    if done.is_file() and not force:
        s = json.loads(done.read_text())
        for k, v in s.items():
            setattr(st, k, v)
        st.cache = str(out)
        return st
    lineage = {src.name}
    try:
        if src.kind == "mavedb":
            check_mavedb(src)
            frames_iter: Iterator[pd.DataFrame] = iter(())
        elif src.kind == "proteingym":
            frames_iter = read_proteingym(src, next((s for s in cfg.labels if s.kind == "alphamissense"), None))
        else:
            frames_iter = READERS[src.kind](src)
        parts: dict[str, list[pd.DataFrame]] = {}
        raw_names: set[str] = set()
        rows_read = 0
        for chunk in frames_iter:
            rows_read += len(chunk)
            raw_names.update(pd.unique(chunk["chrom"]).tolist()[:50])
            chunk = chunk.copy()
            chunk["chrom"] = chunk["chrom"].map({c: normalize_chrom(c) for c in pd.unique(chunk["chrom"])})
            chunk = chunk[chunk["chrom"].isin(chromosomes)]
            if chunk.empty:
                continue
            chunk["ref"] = _compact_alleles(chunk["ref"])
            chunk["alt"] = _compact_alleles(chunk["alt"])
            chunk["cls"] = chunk["cls"].astype(str).astype("category")
            for chrom, g in chunk.groupby("chrom", sort=True, observed=True):
                parts.setdefault(chrom, []).append(g.drop(columns="chrom"))
    except SkipSource as e:
        st.status, st.message = "amber", f"skipped: {e}"
        return st
    except columns.ColumnResolutionError as e:
        st.status, st.message = "red", f"columns did not resolve, source dropped: {e}"
        return st
    except (OSError, ValueError, zipfile.BadZipFile, pd.errors.ParserError) as e:
        st.status, st.message = "red", f"could not read, source dropped: {type(e).__name__}: {e}"
        return st

    frames: dict[str, pd.DataFrame] = {}
    for chrom, ps in parts.items():
        df = pd.concat(ps, ignore_index=True)
        for col in ("ref", "alt", "cls"):
            if not isinstance(df[col].dtype, pd.CategoricalDtype) or col == "cls":
                df[col] = df[col].astype(str)
        df = df.sort_values(["pos", "ref", "alt"], kind="stable").drop_duplicates(["pos", "ref", "alt"], keep="first")
        df["key"] = variant_keys(df["pos"], df["ref"], df["alt"])
        df["cls"] = df["cls"].astype(str)
        frames[chrom] = df.reset_index(drop=True)
    st.rows_read = rows_read
    st.rows_kept = int(sum(len(f) for f in frames.values()))
    st.chromosomes = sorted(frames)
    counts: dict[str, int] = {}
    for f in frames.values():
        for k, v in f["cls"].value_counts().items():
            counts[str(k)] = counts.get(str(k), 0) + int(v)
    st.class_counts = counts
    prefixed = any(str(n).lower().startswith("chr") for n in raw_names)
    st.chrom_naming = "chr-prefixed in source" if prefixed else "no prefix in source; normalised to chr (A-018)"
    st.ref_check, frac = _ref_check(frames, cfg.reference_fasta, cfg.seed)
    if st.rows_kept == 0:
        st.status, st.message = "red", "no rows left on the configured chromosomes; source dropped"
        return st
    if frac is not None and frac < 0.90:
        st.status = "red"
        st.message = (
            f"REF agreement with the reference is {frac:.1%} (<90%): build mismatch suspected (e.g. GRCh37 vs GRCh38). "
            "No liftover is possible offline; source dropped"
        )
        return st
    for chrom, df in frames.items():
        path = out / f"{chrom}.parquet"
        guards.check_write(path, cfg, lineage)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".tmp")
        df.to_parquet(tmp, index=False)
        os.replace(tmp, path)
    st.message = st.message or "ok"
    st.cache = str(out)
    summary = {k: getattr(st, k) for k in ("status", "message", "rows_read", "rows_kept", "class_counts", "chrom_naming", "ref_check", "chromosomes")}
    guards.check_write(done, cfg, lineage)
    done.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return st


def load_chrom(status: SourceStatus, chrom: str) -> pd.DataFrame | None:
    if not status.cache:
        return None
    p = Path(status.cache) / f"{chrom}.parquet"
    return pd.read_parquet(p) if p.is_file() else None


def usable(statuses: list[SourceStatus]) -> list[SourceStatus]:
    return [s for s in statuses if s.status == "green" and s.cache]


# --------------------------------------------------------------------------------------------
# damaging calls (A-005)
# --------------------------------------------------------------------------------------------


def damaging_calls(src: LabelSource, cls: pd.Series, score: pd.Series) -> tuple[np.ndarray, np.ndarray, str]:
    """(labelled mask, damaging mask, rule that fired) for one source over the evaluation variants.

    A-005 order: the source's own class label; else its published score cutoff; else the median.
    Quantile and median thresholds are computed over the variants passed in (the evaluation set).
    """
    cls = cls.astype(str)
    score = pd.to_numeric(score, errors="coerce")
    has_class = cls.isin(src.damaging_classes + src.benign_classes)
    rule = src.damaging_rule
    if rule == "class_label" and has_class.any():
        lab = has_class.to_numpy()
        dmg = cls.isin(src.damaging_classes).to_numpy()
        return lab, dmg & lab, "class_label: " + "|".join(src.damaging_classes)
    if rule == "class_label":
        rule = "score_cutoff" if src.score_cutoff is not None else "median"
    lab = score.notna().to_numpy()
    s = score.to_numpy(dtype=float)
    if not src.higher_is_damaging:
        s = -s
    if rule == "score_cutoff" and src.score_cutoff is not None:
        thr = src.score_cutoff if src.higher_is_damaging else -src.score_cutoff
        desc = f"score_cutoff {src.score_cutoff}"
    else:
        q = 0.5 if rule == "median" or src.score_quantile is None else src.score_quantile
        thr = float(np.nanquantile(s[lab], q)) if lab.any() else np.inf
        desc = f"{'median' if q == 0.5 else f'quantile {q}'} of evaluation scores ({thr:.4g})"
    dmg = np.zeros_like(lab)
    dmg[lab] = s[lab] >= thr
    return lab, dmg, desc
