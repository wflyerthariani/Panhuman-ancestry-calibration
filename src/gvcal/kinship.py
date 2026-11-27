"""Relatedness within each population → a maximal unrelated set (brief §6.6).

Two engines:

- ``plink2 --make-king-table`` when plink2 is on PATH (``kinship.method: auto`` prefers it);
- otherwise KING-robust kinship computed here with numpy, from genotypes of thinned common
  SNVs that ``bcftools`` extracts (``kinship.regions``, default chr20–22, A-042).

KING-robust (Manichaikul et al. 2010, between-family estimator), for samples i, j with
N_Aa(i) ≤ N_Aa(j) counted over sites where both are called:

    φ_ij = (N_{Aa,Aa} − 2·N_{AA,aa}) / (2·N_Aa(i))  +  1/2  −  (N_Aa(i) + N_Aa(j)) / (4·N_Aa(i))

Related means φ ≥ cutoff (default 0.0442, third degree, A-008). The unrelated set is found by
the greedy heuristic: repeatedly drop the sample with the most related partners (ties by
sample ID), then add back any dropped sample that has no related partner left in the set. It
is maximal but **not guaranteed maximum** (A-009).

``king_robust`` and ``greedy_unrelated`` are pure; the rest reads the BCF.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import guards
from .config import Config
from .io import bcftools

DEGREES = ((0.354, "duplicate/MZ twin"), (0.177, "first degree"), (0.0884, "second degree"), (0.0442, "third degree"))


def king_robust(g: np.ndarray) -> np.ndarray:
    """KING-robust kinship matrix from genotypes ``g`` (samples × SNPs; 0/1/2, −1 = missing)."""
    g = np.asarray(g)
    v = (g >= 0).astype(np.float32)
    h = (g == 1).astype(np.float32)
    a0 = (g == 0).astype(np.float32)
    a2 = (g == 2).astype(np.float32)
    hethet = h @ h.T
    ibs0 = a0 @ a2.T + a2 @ a0.T
    het_i = h @ v.T  # [i, j]: hets of i at sites called in j
    het_j = het_i.T
    m = np.minimum(het_i, het_j)
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = (hethet - 2.0 * ibs0) / (2.0 * m) + 0.5 - (het_i + het_j) / (4.0 * m)
    phi = np.where(m > 0, phi, np.nan)
    np.fill_diagonal(phi, 0.5)
    return phi.astype(np.float64)


def degree(phi: float) -> str:
    for cut, name in DEGREES:
        if phi >= cut:
            return name
    return "unrelated"


def greedy_unrelated(ids: list[str], related_pairs: list[tuple[str, str]]) -> list[str]:
    """Greedy maximal independent set (see module docstring). Deterministic."""
    nbr: dict[str, set[str]] = {i: set() for i in ids}
    for a, b in related_pairs:
        if a in nbr and b in nbr and a != b:
            nbr[a].add(b)
            nbr[b].add(a)
    alive = set(ids)
    live = {i: set(n) for i, n in nbr.items()}
    removed: list[str] = []
    while True:
        cand = [(len(live[i]), i) for i in alive if live[i]]
        if not cand:
            break
        _, worst = max(cand, key=lambda t: (t[0], t[1]))
        alive.discard(worst)
        removed.append(worst)
        for x in live.pop(worst):
            live[x].discard(worst)
    for r in sorted(removed):  # make it maximal
        if not (nbr[r] & alive):
            alive.add(r)
    return sorted(alive)


# --------------------------------------------------------------------------------------------
# genotype extraction
# --------------------------------------------------------------------------------------------


def _thin(pos: np.ndarray, min_spacing: int) -> np.ndarray:
    keep, last = [], -(10**12)
    for i, p in enumerate(pos):
        if p - last >= min_spacing:
            keep.append(i)
            last = p
    return np.asarray(keep, dtype=np.int64)


def _parse_gt_block(lines: list[bytes], n: int) -> np.ndarray:
    """Rows of concatenated GTs ('0|1' or '0/1', 3 chars per diploid sample) → dosage (−1 missing)."""
    out = np.full((len(lines), n), -1, dtype=np.int8)
    for r, line in enumerate(lines):
        gt = line.split(b"\t", 1)[1].rstrip(b"\n")
        if len(gt) == 3 * n:
            arr = np.frombuffer(gt, dtype=np.uint8).reshape(n, 3)
            a, b = arr[:, 0], arr[:, 2]
            ok = (a != ord(".")) & (b != ord("."))
            out[r, ok] = (a[ok] - ord("0")) + (b[ok] - ord("0"))
        else:  # irregular widths (haploid calls, multi-digit alleles): slow path
            txt = gt.decode()
            calls, i = [], 0
            for k in range(n):
                j = i
                while j < len(txt) and txt[j] not in "0123456789.":
                    j += 1
                end = j + 3 if j + 1 < len(txt) and txt[j + 1] in "|/" else j + 1
                calls.append(txt[j:end])
                i = end
            for k, c in enumerate(calls):
                alle = c.replace("|", "/").split("/")
                if all(x.isdigit() for x in alle) and len(alle) == 2:
                    out[r, k] = min(2, (alle[0] != "0") + (alle[1] != "0"))
    return out


def extract_genotypes(cfg: Config, samples: list[str], work: Path, log=print) -> tuple[list[str], np.ndarray, int]:
    """Thinned common biallelic SNVs over ``kinship.regions`` → (sample order, genotypes, n_snps)."""
    exe = cfg.census.bcftools
    kc = cfg.kinship
    samples_file = work / "kinship_samples.txt"
    guards.check_write(samples_file, cfg)
    work.mkdir(parents=True, exist_ok=True)
    samples_file.write_text("".join(f"{s}\n" for s in samples))
    blocks, order = [], None
    per_region_cap = max(1, kc.max_snps // max(1, len(kc.regions)))
    for region in kc.regions:
        chrom = region.split(":")[0]
        bcf = cfg.bcf_for(chrom)
        if not bcf or not os.path.exists(bcf):
            log(f"kinship: {region}: BCF not found, skipped")
            continue
        with bcftools.pipeline(bcftools.kinship_site_commands(exe, bcf, region, kc.min_af), nice=cfg.census.nice) as s:
            sites = pd.read_csv(s, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"], dtype={"chrom": str, "ref": str, "alt": str})
        if sites.empty:
            continue
        keep = _thin(sites["pos"].to_numpy(), kc.min_spacing_bp)
        if keep.size > per_region_cap:
            keep = keep[np.linspace(0, keep.size - 1, per_region_cap).astype(np.int64)]
        targets = work / f"kinship_targets_{chrom}.tsv"
        guards.check_write(targets, cfg)
        sites.iloc[keep][["chrom", "pos"]].to_csv(targets, sep="\t", header=False, index=False)
        hdr = subprocess.run(
            [exe, "view", "-h", "-S", str(samples_file), "--force-samples", bcf], capture_output=True, text=True, check=True
        ).stdout.splitlines()[-1].split("\t")[9:]
        if order is None:
            order = hdr
        elif hdr != order:
            raise RuntimeError("sample order differs between chromosome files")
        lines = []
        with bcftools.pipeline(bcftools.kinship_genotype_commands(exe, bcf, region, str(targets), str(samples_file)), nice=cfg.census.nice) as s:
            for line in s:
                lines.append(line)
                if len(lines) >= 20_000:
                    blocks.append(_parse_gt_block(lines, len(order)))
                    lines = []
        if lines:
            blocks.append(_parse_gt_block(lines, len(order)))
        log(f"kinship: {region}: {keep.size:,} SNVs after thinning")
    if not blocks or order is None:
        return [], np.zeros((0, 0), dtype=np.int8), 0
    g = np.concatenate(blocks, axis=0).T  # samples × SNPs
    return order, g, int(g.shape[1])


def _plink2_pairs(cfg: Config, samples: list[str], work: Path) -> pd.DataFrame | None:
    exe = shutil.which(cfg.kinship.plink2)
    if not exe:
        return None
    frames = []
    keep = work / "plink_keep.txt"
    guards.check_write(keep, cfg)
    work.mkdir(parents=True, exist_ok=True)
    keep.write_text("".join(f"{s}\n" for s in samples))
    for region in cfg.kinship.regions:
        chrom = region.split(":")[0]
        bcf = cfg.bcf_for(chrom)
        if not bcf or not os.path.exists(bcf):
            continue
        prefix = work / f"plink_{chrom}"
        cmd = [exe, "--bcf", bcf, "--keep", str(keep), "--chr", chrom, "--maf", str(cfg.kinship.min_af), "--snps-only", "--max-alleles", "2",
               "--bp-space", str(cfg.kinship.min_spacing_bp), "--make-king-table", "counts", "--out", str(prefix), "--threads", str(cfg.census.workers)]
        subprocess.run(cmd, capture_output=True, check=True)
        t = pd.read_csv(f"{prefix}.kin0", sep="\t")
        frames.append(t)
    if not frames:
        return None
    t = pd.concat(frames)
    id1 = "IID1" if "IID1" in t else "#IID1"
    return t.rename(columns={id1: "sample_1", "IID2": "sample_2", "KINSHIP": "phi"})[["sample_1", "sample_2", "phi"]]


# --------------------------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------------------------


@dataclass
class KinshipResult:
    summary: pd.DataFrame
    pairs: pd.DataFrame
    membership: pd.DataFrame
    method: str
    n_snps: int
    notes: list[str] = field(default_factory=list)


def run(cfg: Config, panel: pd.DataFrame, log=print) -> KinshipResult:
    work = Path(cfg.out_dir) / "cache" / "kinship"
    method = cfg.kinship.method
    notes: list[str] = []
    samples = panel["sample_id"].tolist()
    pair_rows = []
    n_snps = 0
    used = "king_numpy"
    plink_pairs = None
    if method in ("auto", "plink2"):
        plink_pairs = _plink2_pairs(cfg, samples, work)
        if plink_pairs is None and method == "plink2":
            notes.append("plink2 requested but not found on PATH; fell back to KING-robust in numpy")
    if plink_pairs is not None:
        used = "plink2 --make-king-table"
        pop_of = dict(zip(panel["sample_id"], panel["population"]))
        plink_pairs = plink_pairs[plink_pairs["sample_1"].map(pop_of) == plink_pairs["sample_2"].map(pop_of)]
        for r in plink_pairs.itertuples(index=False):
            pair_rows.append({"population": pop_of[r.sample_1], "sample_1": r.sample_1, "sample_2": r.sample_2, "phi": float(r.phi)})
    else:
        order, g, n_snps = extract_genotypes(cfg, samples, work, log)
        if n_snps == 0:
            notes.append("no genotypes extracted (no BCF for kinship.regions?); every sample treated as unrelated")
        col = {s: i for i, s in enumerate(order)}
        for pop, grp in panel.groupby("population", sort=True):
            ids = [s for s in grp["sample_id"] if s in col]
            if len(ids) < 2 or n_snps == 0:
                continue
            phi = king_robust(g[[col[s] for s in ids]])
            iu = np.triu_indices(len(ids), 1)
            for a, b, f in zip(iu[0], iu[1], phi[iu]):
                pair_rows.append({"population": pop, "sample_1": ids[a], "sample_2": ids[b], "phi": float(f)})
    pairs = pd.DataFrame(pair_rows, columns=["population", "sample_1", "sample_2", "phi"])
    cut = cfg.kinship.cutoff
    related = pairs[pairs["phi"] >= cut].copy()
    related["degree"] = related["phi"].map(degree)
    rows, mem = [], []
    for (region, pop), grp in panel.groupby(["region", "population"], sort=True):
        ids = sorted(grp["sample_id"])
        rp = related[related["population"] == pop]
        unrel = greedy_unrelated(ids, list(zip(rp["sample_1"], rp["sample_2"])))
        pp = pairs[pairs["population"] == pop]
        rows.append(
            {
                "population": pop,
                "region": region,
                "n_total": len(ids),
                "pairs_tested": len(pp),
                "related_pairs": len(rp),
                "max_phi": float(pp["phi"].max()) if len(pp) else float("nan"),
                "n_unrelated": len(unrel),
                "unrelated_fraction": len(unrel) / len(ids) if ids else float("nan"),
                "unrelated_set_empty": len(unrel) == 0,
                "unrelated_set_near_empty": len(unrel) <= cfg.kinship.near_empty_max,
                "method": used,
                "algorithm": "greedy maximal independent set (heuristic; maximal, not guaranteed maximum)",
            }
        )
        s_un = set(unrel)
        mem += [{"sample_id": s, "population": pop, "region": region, "unrelated": s in s_un} for s in ids]
    return KinshipResult(pd.DataFrame(rows), related.sort_values(["population", "sample_1", "sample_2"]).reset_index(drop=True), pd.DataFrame(mem), used, n_snps, notes)
