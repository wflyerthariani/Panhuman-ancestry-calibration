"""Per-population × allele-frequency-bin variant counts (brief §6.3).

How it runs:

1. The requested chromosomes are cut into chunks (``census.chunk_bp``, default 10 Mb).
2. Each chunk is one bcftools pass that counts **every population at once** with
   ``+fill-tags -S`` (A-066): ``view -S <panel> -r <chunk> | +fill-tags -S <groups> -t AC,AN |
   query``. Same numbers as the brief's per-population pipeline, about 78× less reading.
3. The output is streamed into pandas in blocks of 250k records and aggregated on the fly. A
   whole chromosome is never held in memory.
4. Each chunk's result is cached as Parquet, so a rerun or an interrupted run picks up where
   it stopped.

What is kept per chunk:

- ``counts``: per population (and per region) × bin, the number of observed variants
  (alternate allele count ≥ 1). These are the "all variants" counts.
- ``variants`` / ``members``: only variants that match a label source, with their panel-wide
  AF and the populations they were observed in. Damaging calls are made later from these, so
  any damaging rule (class label, cutoff, quantile) can be applied without re-reading the BCF.

Labelled counts, the ones that set the noise floor, are produced in ``aggregate``.
"""

from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import os
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import guards
from .config import Config
from .io import bcftools
from .io import labels as lab

CACHE_VERSION = 3
TRANSFORMS = ("exact", "pos_minus_1", "pos_plus_1", "ref_alt_swap")  # A-019 repairs (§6.4)
BLOCK_ROWS = 250_000


# --------------------------------------------------------------------------------------------
# planning
# --------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Chunk:
    chrom: str
    start: int
    end: int
    bcf: str

    @property
    def region(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}"

    @property
    def tag(self) -> str:
        return f"{self.chrom}_{self.start}_{self.end}"


def parse_region_arg(arg: str | None, chromosomes: list[str]) -> list[tuple[str, int | None, int | None]]:
    if not arg:
        return [(c, None, None) for c in chromosomes]
    out = []
    for part in arg.split(","):
        part = part.strip()
        if not part:
            continue
        if ":" in part:
            c, rng = part.split(":", 1)
            a, b = rng.replace(",", "").split("-")
            out.append((lab.normalize_chrom(c), int(a), int(b)))
        else:
            out.append((lab.normalize_chrom(part), None, None))
    return out


def plan_chunks(cfg: Config, region_arg: str | None) -> tuple[list[Chunk], list[str]]:
    notes: list[str] = []
    chunks: list[Chunk] = []
    exe = cfg.census.bcftools
    for chrom, a, b in parse_region_arg(region_arg, cfg.callset.chromosomes):
        bcf = cfg.bcf_for(chrom)
        ex = cfg.excluded_by(bcf)
        if ex is not None:
            notes.append(f"{chrom}: {bcf} belongs to excluded data {ex.name!r} (A-022); skipped")
            continue
        if not bcf or not os.path.exists(bcf):
            notes.append(f"{chrom}: BCF not found ({bcf}); skipped")
            continue
        if not bcftools.index_path(bcf):
            notes.append(f"{chrom}: no .csi/.tbi index for {bcf}; skipped")
            continue
        if a is None:
            length = bcftools.contig_lengths(bcf, exe).get(chrom, 0)
            if not length and cfg.reference_fasta and os.path.exists(cfg.reference_fasta + ".fai"):
                for line in Path(cfg.reference_fasta + ".fai").read_text().splitlines():
                    p = line.split("\t")
                    if p[0] == chrom:
                        length = int(p[1])
            if not length:
                length = bcftools.max_position(bcf, chrom, exe)
                notes.append(f"{chrom}: no contig length in header or reference; used last record position {length}")
            a, b = 1, length
        step = max(1, cfg.census.chunk_bp)
        s = a
        while s <= b:
            e = min(b, s + step - 1)
            chunks.append(Chunk(chrom, s, e, bcf))
            s = e + 1
    return chunks, notes


# --------------------------------------------------------------------------------------------
# signature and setup files
# --------------------------------------------------------------------------------------------


def signature(cfg: Config, panel: pd.DataFrame, statuses: list[lab.SourceStatus]) -> str:
    payload = {
        "v": CACHE_VERSION,
        "panel": sorted(zip(panel["sample_id"], panel["population"], panel["region"])),
        "bins": [asdict(b) for b in cfg.census.af_bins],
        "labels": sorted((s.name, Path(s.cache).name if s.cache else "") for s in lab.usable(statuses)),  # signature, not path
        "bcf": cfg.callset.bcf,
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]


def _setup_files(cfg: Config, d: Path, panel: pd.DataFrame) -> tuple[Path, Path, list[str], list[str], list[str]]:
    """samples.txt, groups.tsv; returns tags (one per population) in population order."""
    pops = sorted(panel["population"].unique())
    regions = sorted(panel["region"].unique())
    tags = [f"p{i:03d}" for i in range(len(pops))]
    tag_of = dict(zip(pops, tags))
    samples, groups = d / "samples.txt", d / "groups.tsv"
    for p in (samples, groups):
        guards.check_write(p, cfg)
    d.mkdir(parents=True, exist_ok=True)
    samples.write_text("".join(f"{s}\n" for s in panel["sample_id"]))
    groups.write_text("".join(f"{s}\t{tag_of[p]},ALL\n" for s, p in zip(panel["sample_id"], panel["population"])))
    return samples, groups, pops, tags, regions


# --------------------------------------------------------------------------------------------
# the worker (top-level so that it pickles)
# --------------------------------------------------------------------------------------------


def _label_indexes(label_caches: dict[str, str], chrom: str) -> dict[str, pd.Index]:
    out = {}
    for name, cache in label_caches.items():
        p = Path(cache) / f"{chrom}.parquet"
        if p.is_file():
            keys = pd.read_parquet(p, columns=["key"])["key"].to_numpy(dtype=np.uint64)
            out[name] = pd.Index(keys)
    return out


def _explode_multiallelic(df: pd.DataFrame, ac_cols: list[str]) -> pd.DataFrame:
    multi = df["alt"].str.contains(",", regex=False)
    if not multi.any():
        return df
    m = df[multi].copy()
    for col in ["alt"] + ac_cols:
        m[col] = m[col].astype(str).str.split(",")
    m = m.explode(["alt"] + ac_cols, ignore_index=True)
    return pd.concat([df[~multi], m], ignore_index=True).sort_values(["pos", "ref", "alt"], kind="stable")


def run_chunk(job: dict) -> dict:
    """Count one chunk. Writes ``<tag>.counts.parquet``, ``.variants.parquet``, ``.members.parquet``, ``.done``."""
    t0 = time.time()
    chunk = Chunk(**job["chunk"])
    out = Path(job["dir"])
    k = len(job["tags"])
    bins = job["bins"]  # list of [name, lo, hi]
    nb = len(bins)
    pop_region = np.asarray(job["pop_region"], dtype=np.int64)
    nr = int(pop_region.max()) + 1 if k else 0
    region_m = np.zeros((k, nr), dtype=np.int32)
    region_m[np.arange(k), pop_region] = 1
    max_hi = max(b[2] for b in bins)
    global_af = job["af_source"] == "global"

    idx = _label_indexes(job["label_caches"], chunk.chrom)
    names = sorted(idx)
    counts = np.zeros((nb + 1, k), dtype=np.int64)  # last row: any AF
    rcounts = np.zeros((nb + 1, nr), dtype=np.int64)
    repair = {n: {t: 0 for t in TRANSFORMS} for n in names}
    var_parts, mem_parts = [], []
    n_records = 0
    vid_base = 0

    ac_cols = [f"ac_{t}" for t in job["tags"]]
    an_cols = [f"an_{t}" for t in job["tags"]]
    cmds = bcftools.census_commands(job["exe"], chunk.bcf, chunk.region, job["samples"], job["groups"], job["tags"] + ["ALL"])
    # the query prints AC/AN (overall INFO, recomputed by fill-tags), then each group, then ALL
    colnames = ["chrom", "pos", "ref", "alt", "ac_info", "an_info"] + [c for pair in zip(ac_cols, an_cols) for c in pair] + ["ac_all", "an_all"]
    dtypes = {c: str for c in ("chrom", "ref", "alt", "ac_info", "ac_all", *ac_cols)}
    with bcftools.pipeline(cmds, nice=job["nice"]) as stream:
        reader = pd.read_csv(
            stream, sep="\t", header=None, names=colnames, dtype=dtypes, chunksize=BLOCK_ROWS, na_values=["."], keep_default_na=False
        )
        for df in reader:
            n_records += len(df)
            df = df[(df["pos"] >= chunk.start) & (df["pos"] <= chunk.end)]  # records are assigned to the chunk holding their POS
            if df.empty:
                continue
            df = _explode_multiallelic(df, ac_cols + ["ac_all"])
            ac = df[ac_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(dtype=np.int64)
            an = df[an_cols].fillna(0).to_numpy(dtype=np.int64)
            ac_all = pd.to_numeric(df["ac_all"], errors="coerce").fillna(0).to_numpy(dtype=np.int64)
            an_all = df["an_all"].fillna(0).to_numpy(dtype=np.int64)
            af = np.divide(ac_all, an_all, out=np.full(len(df), np.nan), where=an_all > 0)
            obs = ac > 0
            robs = (obs.astype(np.int32) @ region_m) > 0
            if global_af:
                for j, (_, lo, hi) in enumerate(bins):
                    inb = (af >= lo) & (af < hi)
                    counts[j] += (obs & inb[:, None]).sum(axis=0)
                    rcounts[j] += (robs & inb[:, None]).sum(axis=0)
            else:
                paf = np.divide(ac, an, out=np.full(ac.shape, np.nan), where=an > 0)
                for j, (_, lo, hi) in enumerate(bins):
                    inb = (paf >= lo) & (paf < hi)
                    counts[j] += (obs & inb).sum(axis=0)
                    rcounts[j] += (((obs & inb).astype(np.int32) @ region_m) > 0).sum(axis=0)
            counts[nb] += obs.sum(axis=0)
            rcounts[nb] += robs.sum(axis=0)

            if not names:
                continue
            pos = df["pos"].to_numpy(dtype=np.int64)
            ref = df["ref"].to_numpy(dtype=object)
            alt = df["alt"].to_numpy(dtype=object)
            keys = {
                "exact": lab.variant_keys(pos, ref, alt),
                "pos_minus_1": lab.variant_keys(pos - 1, ref, alt),
                "pos_plus_1": lab.variant_keys(pos + 1, ref, alt),
                "ref_alt_swap": lab.variant_keys(pos, alt, ref),
            }
            codes = {}
            any_match = np.zeros(len(df), dtype=bool)
            for n in names:
                code = np.zeros(len(df), dtype=np.int8)
                for ti, t in enumerate(TRANSFORMS, start=1):
                    hit = idx[n].get_indexer(keys[t]) >= 0
                    repair[n][t] += int(hit.sum())
                    code[(code == 0) & hit] = ti
                codes[n] = code
                any_match |= code > 0
            keep = any_match & obs.any(axis=1)
            if global_af:  # with population-level AF every observed labelled variant is kept
                keep &= np.nan_to_num(af, nan=1.0) < max_hi
            if not keep.any():
                continue
            sel = np.nonzero(keep)[0]
            vid = vid_base + np.arange(sel.size, dtype=np.int64)
            vid_base += sel.size
            v = pd.DataFrame(
                {
                    "vid": vid,
                    "pos": pos[sel],
                    "ref": ref[sel],
                    "alt": alt[sel],
                    "af": af[sel],
                    "ac_all": ac_all[sel],
                    "an_all": an_all[sel],
                }
            )
            for n in names:
                v[f"match_{n}"] = codes[n][sel]
            var_parts.append(v)
            r, c = np.nonzero(obs[sel])
            mem_parts.append(
                pd.DataFrame(
                    {
                        "vid": vid[r],
                        "pop": c.astype(np.int16),
                        "ac": ac[sel][r, c].astype(np.int32),
                        "an": an[sel][r, c].astype(np.int32),
                    }
                )
            )

    rows = []
    bin_names = [b[0] for b in bins] + ["any_af"]
    for j, bn in enumerate(bin_names):
        for i in range(k):
            rows.append({"level": "population", "unit": i, "af_bin": bn, "n_observed": int(counts[j, i])})
        for i in range(nr):
            rows.append({"level": "region", "unit": i, "af_bin": bn, "n_observed": int(rcounts[j, i])})
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_parquet(out / f"{chunk.tag}.counts.parquet", index=False)
    vcols = ["vid", "pos", "ref", "alt", "af", "ac_all", "an_all"] + [f"match_{n}" for n in names]
    variants = pd.concat(var_parts, ignore_index=True) if var_parts else pd.DataFrame({c: [] for c in vcols})
    members = pd.concat(mem_parts, ignore_index=True) if mem_parts else pd.DataFrame({"vid": [], "pop": [], "ac": [], "an": []})
    variants.to_parquet(out / f"{chunk.tag}.variants.parquet", index=False)
    members.to_parquet(out / f"{chunk.tag}.members.parquet", index=False)
    info = {"chunk": asdict(chunk), "records": n_records, "seconds": round(time.time() - t0, 2), "repair": repair, "labelled_variants": int(len(variants))}
    (out / f"{chunk.tag}.done").write_text(json.dumps(info, sort_keys=True) + "\n")
    return info


# --------------------------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------------------------


def run(
    cfg: Config,
    panel: pd.DataFrame,
    statuses: list[lab.SourceStatus],
    region_arg: str | None,
    workers: int | None,
    dry_run: bool = False,
    log=print,
) -> dict:
    chunks, notes = plan_chunks(cfg, region_arg)
    sig = signature(cfg, panel, statuses)
    d = Path(cfg.out_dir) / "cache" / "census" / sig
    samples, groups, pops, tags, regions = (None, None, [], [], [])
    if not dry_run:
        samples, groups, pops, tags, regions = _setup_files(cfg, d, panel)
    else:
        pops = sorted(panel["population"].unique())
        tags = [f"p{i:03d}" for i in range(len(pops))]
        regions = sorted(panel["region"].unique())
    region_of_pop = panel.drop_duplicates("population").set_index("population")["region"].to_dict()
    pop_region = [regions.index(region_of_pop[p]) for p in pops]
    label_caches = {s.name: s.cache for s in lab.usable(statuses)}
    if not label_caches:
        notes.append("no usable label source: labelled counts will be empty (A-019)")
    bins = [[b.name, b.lo, b.hi] for b in cfg.census.af_bins]
    for s in lab.usable(statuses):
        guards.check_write(d / "x.parquet", cfg, {s.name})  # ClinVar-derived chunks live here

    jobs, cached = [], []
    for c in chunks:
        if (d / f"{c.tag}.done").is_file():
            cached.append(c)
            continue
        jobs.append(
            {
                "chunk": asdict(c),
                "dir": str(d),
                "exe": cfg.census.bcftools,
                "samples": str(samples),
                "groups": str(groups),
                "tags": tags,
                "bins": bins,
                "af_source": cfg.census.af_source,
                "pop_region": pop_region,
                "label_caches": label_caches,
                "nice": cfg.census.nice,
            }
        )
    log(f"census: {len(chunks)} chunks ({len(cached)} cached, {len(jobs)} to run), {len(pops)} populations, cache {d}")
    if dry_run:
        if chunks:
            example = bcftools.census_commands(cfg.census.bcftools, chunks[0].bcf, chunks[0].region, "<samples.txt>", "<groups.tsv>", tags[:2] + ["...", "ALL"])
            log("dry run; first chunk would run:\n  " + bcftools.describe(example))
        return {"chunks": chunks, "cached": cached, "dir": d, "notes": notes, "pops": pops, "regions": regions, "pop_regions": region_of_pop, "signature": sig, "infos": []}

    infos = []
    n_workers = max(1, min(workers or cfg.census.workers, len(jobs) or 1))
    t0 = time.time()
    done_n = 0
    if jobs:
        with cf.ProcessPoolExecutor(max_workers=n_workers) as ex:
            futs = {ex.submit(run_chunk, j): j for j in jobs}
            for f in cf.as_completed(futs):
                j = futs[f]
                try:
                    info = f.result()
                except Exception as e:  # one failed chunk must not stop the others
                    notes.append(f"{Chunk(**j['chunk']).region}: FAILED ({type(e).__name__}: {str(e)[:300]})")
                    log(f"  chunk {Chunk(**j['chunk']).region} FAILED: {e}")
                    continue
                done_n += 1
                infos.append(info)
                el = time.time() - t0
                eta = el / done_n * (len(jobs) - done_n)
                log(
                    f"  [{done_n}/{len(jobs)}] {Chunk(**j['chunk']).region}: {info['records']:,} records in {info['seconds']:.0f}s; "
                    f"elapsed {el / 60:.1f} min, ETA {eta / 60:.1f} min"
                )
    for c in cached:
        infos.append(json.loads((d / f"{c.tag}.done").read_text()))
    return {"chunks": chunks, "cached": cached, "dir": d, "notes": notes, "pops": pops, "regions": regions, "pop_regions": region_of_pop, "signature": sig, "infos": infos}


# --------------------------------------------------------------------------------------------
# aggregation
# --------------------------------------------------------------------------------------------


def _done_chunks(d: Path, chunks: list[Chunk]) -> list[Chunk]:
    return [c for c in chunks if (d / f"{c.tag}.done").is_file()]


def aggregate(cfg: Config, result: dict, statuses: list[lab.SourceStatus]) -> dict:
    """Combine cached chunks into census tables and per-source analysis sets.

    Returns tables: counts (population), region_counts, coverage, repairs, and
    ``analysis[source] = (variants, members)`` with damaging calls applied per bin.
    """
    d: Path = result["dir"]
    pops, regions = result["pops"], result["regions"]
    chunks = _done_chunks(d, result["chunks"])
    usable = {s.name: s for s in lab.usable(statuses)}
    decisions: list[dict] = []
    if not chunks:
        return {"counts": pd.DataFrame(), "region_counts": pd.DataFrame(), "analysis": {}, "decisions": decisions, "repairs": pd.DataFrame(), "chunks": []}

    cnt = pd.concat([pd.read_parquet(d / f"{c.tag}.counts.parquet") for c in chunks], ignore_index=True)
    cnt = cnt.groupby(["level", "unit", "af_bin"], as_index=False)["n_observed"].sum()

    # repairs (§6.4): if a source never matches exactly, try the transforms in order
    rep_tot: dict[str, dict[str, int]] = {n: {t: 0 for t in TRANSFORMS} for n in usable}
    for c in chunks:
        info = json.loads((d / f"{c.tag}.done").read_text())
        for n, r in info.get("repair", {}).items():
            if n in rep_tot:
                for t, v in r.items():
                    rep_tot[n][t] += int(v)
    chosen: dict[str, str] = {}
    for n, r in rep_tot.items():
        if r["exact"] > 0:
            chosen[n] = "exact"
            continue
        best = max(TRANSFORMS[1:], key=lambda t: r[t])
        if r[best] > 0:
            chosen[n] = best
            decisions.append(
                {
                    "id": f"RT-labels-{n}",
                    "confidence": "low",
                    "decision": f"label source {n!r} had zero exact (chrom, pos, ref, alt) overlap with the callset; used repair {best!r}",
                    "detail": f"matches per transform: {r}. Repairs tried in order: {', '.join(TRANSFORMS[1:])} (chromosome prefix is always normalised).",
                }
            )
        else:
            decisions.append(
                {
                    "id": f"RT-labels-{n}",
                    "confidence": "low",
                    "decision": f"label source {n!r} has zero overlap with the callset under every repair; dropped",
                    "detail": f"matches per transform: {r}",
                }
            )
    repairs = pd.DataFrame([{"source": n, **r, "chosen": chosen.get(n, "dropped")} for n, r in sorted(rep_tot.items())])

    # variants and members, with per-chunk vids made global
    vparts, mparts = [], []
    offset = 0
    for c in chunks:
        v = pd.read_parquet(d / f"{c.tag}.variants.parquet")
        m = pd.read_parquet(d / f"{c.tag}.members.parquet")
        if v.empty:
            continue
        v["vid"] = v["vid"].astype(np.int64) + offset
        m["vid"] = m["vid"].astype(np.int64) + offset
        offset = int(v["vid"].max()) + 1
        v.insert(0, "chrom", c.chrom)
        vparts.append(v)
        mparts.append(m)
    V = pd.concat(vparts, ignore_index=True) if vparts else pd.DataFrame()
    M = pd.concat(mparts, ignore_index=True) if mparts else pd.DataFrame()

    region_idx = {r: i for i, r in enumerate(regions)}
    panel_regions = cfg_pop_regions(result)
    analysis = {}
    lab_rows = []
    for n, s in usable.items():
        if n not in chosen or V.empty or f"match_{n}" not in V:
            continue
        code = TRANSFORMS.index(chosen[n]) + 1
        vs = V[V[f"match_{n}"] == code].copy()
        if vs.empty:
            continue
        # look up class/score in the label cache under the chosen transform
        looked = []
        for chrom, g in vs.groupby("chrom", sort=True):
            tbl = lab.load_chrom(s, chrom)
            if tbl is None:
                continue
            p = g["pos"].to_numpy(np.int64)
            r_, a_ = g["ref"].to_numpy(object), g["alt"].to_numpy(object)
            if chosen[n] == "pos_minus_1":
                k = lab.variant_keys(p - 1, r_, a_)
            elif chosen[n] == "pos_plus_1":
                k = lab.variant_keys(p + 1, r_, a_)
            elif chosen[n] == "ref_alt_swap":
                k = lab.variant_keys(p, a_, r_)
            else:
                k = lab.variant_keys(p, r_, a_)
            ix = pd.Index(tbl["key"].to_numpy(np.uint64)).get_indexer(k)
            g = g[ix >= 0].copy()
            ix = ix[ix >= 0]
            g["cls"] = tbl["cls"].astype(str).to_numpy()[ix]
            g["score"] = tbl["score"].to_numpy()[ix]
            looked.append(g)
        if not looked:
            continue
        vs = pd.concat(looked, ignore_index=True)
        ms = M[M["vid"].isin(vs["vid"])].copy()
        src = cfg.label(n)
        bin_tables = {}
        for b in cfg.census.af_bins:
            if cfg.census.af_source == "global":
                vin = vs[(vs["af"] >= b.lo) & (vs["af"] < b.hi)]
                mb = ms[ms["vid"].isin(vin["vid"])]
            else:
                paf = ms["ac"] / ms["an"].where(ms["an"] > 0)
                mb = ms[(paf >= b.lo) & (paf < b.hi)]
                vin = vs[vs["vid"].isin(mb["vid"])]
            labelled, damaging, rule = lab.damaging_calls(src, vin["cls"], vin["score"])
            vin = vin.assign(labelled=labelled, damaging=damaging)
            mb = mb.merge(vin[["vid", "labelled", "damaging"]], on="vid")
            mb = mb[mb["labelled"]]
            per_pop = mb.groupby("pop").agg(n_labelled=("vid", "size"), n_damaging=("damaging", "sum"))
            mb = mb.assign(region=[panel_regions[pops[i]] for i in mb["pop"]])
            per_reg = mb.drop_duplicates(["vid", "region"]).groupby("region").agg(n_labelled=("vid", "size"), n_damaging=("damaging", "sum"))
            for i, pname in enumerate(pops):
                r = per_pop.loc[i] if i in per_pop.index else None
                lab_rows.append(
                    {
                        "level": "population",
                        "name": pname,
                        "region": panel_regions[pname],
                        "af_bin": b.name,
                        "source": n,
                        "n_labelled": int(r["n_labelled"]) if r is not None else 0,
                        "n_damaging": int(r["n_damaging"]) if r is not None else 0,
                        "damaging_rule": rule,
                    }
                )
            for rname in regions:
                r = per_reg.loc[rname] if rname in per_reg.index else None
                lab_rows.append(
                    {
                        "level": "region",
                        "name": rname,
                        "region": rname,
                        "af_bin": b.name,
                        "source": n,
                        "n_labelled": int(r["n_labelled"]) if r is not None else 0,
                        "n_damaging": int(r["n_damaging"]) if r is not None else 0,
                        "damaging_rule": rule,
                    }
                )
            bin_tables[b.name] = rule
        analysis[n] = {"variants": vs, "members": ms, "rules": bin_tables}

    # all-variant counts in the same long layout
    all_rows = []
    for _, r in cnt.iterrows():
        if r["level"] == "population":
            name = pops[int(r["unit"])]
            region = panel_regions[name]
        else:
            name = regions[int(r["unit"])]
            region = name
        all_rows.append({"level": r["level"], "name": name, "region": region, "af_bin": r["af_bin"], "source": "all", "n_labelled": int(r["n_observed"]), "n_damaging": np.nan, "damaging_rule": ""})
    long = pd.DataFrame(all_rows + lab_rows)
    if not long.empty:
        long = long.rename(columns={"n_labelled": "n_variants"})
        order = {b.name: i for i, b in enumerate(cfg.census.af_bins)}
        order["any_af"] = len(order)
        long["_b"] = long["af_bin"].map(order)
        long["_s"] = long["source"].map(lambda x: (0, "") if x == "all" else (1, x))
        long = long.sort_values(["level", "_s", "_b", "region", "name"], kind="stable").drop(columns=["_b", "_s"]).reset_index(drop=True)
    return {
        "counts": long[long["level"] == "population"].drop(columns="level").reset_index(drop=True) if not long.empty else long,
        "region_counts": long[long["level"] == "region"].drop(columns=["level", "region"]).reset_index(drop=True) if not long.empty else long,
        "analysis": analysis,
        "decisions": decisions,
        "repairs": repairs,
        "chunks": chunks,
    }


def cfg_pop_regions(result: dict) -> dict[str, str]:
    return result.get("pop_regions") or {}


def save_analysis(cfg: Config, analysis: dict, sig: str) -> list[Path]:
    """Per-source variant/member sets for downstream stages (Gate B with model scores)."""
    out = []
    d = Path(cfg.out_dir) / "census" / "analysis"
    for n, a in analysis.items():
        for part in ("variants", "members"):
            p = d / f"{n}.{part}.parquet"
            guards.check_write(p, cfg, {n})
            p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_name(p.name + ".tmp")
            a[part].to_parquet(tmp, index=False)
            os.replace(tmp, p)
            out.append(p)
    meta = d / "analysis.json"
    guards.check_write(meta, cfg, set(analysis))
    meta.write_text(json.dumps({"signature": sig, "sources": sorted(analysis), "rules": {n: a["rules"] for n, a in analysis.items()}}, indent=2, sort_keys=True) + "\n")
    out.append(meta)
    return out
