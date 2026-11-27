"""AUROC precision, membership-test power and held-out sizing (brief §5.4, §5.5).

Pure functions: arrays and numbers in, arrays and numbers out. No I/O.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping, Sequence

import numpy as np
from scipy import stats

# --------------------------------------------------------------------------------------------
# §5.4(a) Hanley–McNeil
# --------------------------------------------------------------------------------------------


def hanley_mcneil_se(auc: float | np.ndarray, n_pos: float | np.ndarray, n_neg: float | np.ndarray) -> np.ndarray:
    """Hanley & McNeil (1982) standard error of an AUROC.

    SE = sqrt([A(1−A) + (n₁−1)(Q₁−A²) + (n₂−1)(Q₂−A²)] / (n₁ n₂)),
    Q₁ = A/(2−A), Q₂ = 2A²/(1+A). ``n_pos`` = n₁ (positives), ``n_neg`` = n₂ (negatives).
    Returns NaN where either class is empty.
    """
    a = np.asarray(auc, dtype=float)
    n1 = np.asarray(n_pos, dtype=float)
    n2 = np.asarray(n_neg, dtype=float)
    q1 = a / (2.0 - a)
    q2 = 2.0 * a * a / (1.0 + a)
    num = a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n2 - 1) * (q2 - a * a)
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.sqrt(num / (n1 * n2))
    return np.where((n1 > 0) & (n2 > 0), se, np.nan)


def null_auc_se(n: float | np.ndarray) -> np.ndarray:
    """SE of a membership-attack AUC under the null (A = 0.5), n withheld and n retained.

    Q₁ = Q₂ = 1/3, Q − A² = 1/12, so SE(n) = sqrt((0.25 + (n − 1)/6) / n²).
    """
    return hanley_mcneil_se(0.5, n, n)


def z_for(confidence: float, two_sided: bool) -> float:
    """Normal quantile for an upper confidence bound.

    One-sided (the brief's formula): z = Φ⁻¹(confidence) = 1.645 at 0.95.
    Two-sided: z = Φ⁻¹(1 − (1 − confidence)/2) = 1.960 at 0.95.
    """
    if not 0.5 < confidence < 1.0:
        raise ValueError("confidence must be in (0.5, 1)")
    return float(stats.norm.ppf(1 - (1 - confidence) / 2) if two_sided else stats.norm.ppf(confidence))


def auc_upper_bound(n: float | np.ndarray, confidence: float = 0.95, two_sided: bool = False) -> np.ndarray:
    """Upper confidence bound on the null membership AUC with n per side, capped at 1."""
    return np.minimum(1.0, 0.5 + z_for(confidence, two_sided) * null_auc_se(n))


def min_n_for_threshold(
    threshold: float = 0.60, confidence: float = 0.95, two_sided: bool = False, n_max: int = 10_000_000
) -> int:
    """Smallest n per side for which 0.5 + z·SE(n) < ``threshold`` (solved, not hardcoded).

    At threshold 0.60, one-sided 95%: 46 per side (SE(45) = 0.0612 gives 0.6007, just above).
    The brief's "≈ 45" comes from rounding the SE condition SE < 0.0608. Two-sided: 66.
    """
    if not 0.5 < threshold < 1.0:
        raise ValueError("threshold must be in (0.5, 1): an upper bound at or below 0.5 is unreachable")
    z = z_for(confidence, two_sided)

    def passes(n: int) -> bool:
        return bool(0.5 + z * float(null_auc_se(n)) < threshold)

    lo, hi = 1, 2
    while not passes(hi):
        lo, hi = hi, hi * 2
        if hi > n_max:
            raise ValueError(f"threshold {threshold} needs more than {n_max} per side")
    while hi - lo > 1:  # SE(n) is strictly decreasing, so bisection is exact
        mid = (lo + hi) // 2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    return hi if not passes(lo) else lo


# --------------------------------------------------------------------------------------------
# §5.4(b) paired AUROC-delta precision
# --------------------------------------------------------------------------------------------


def auroc(scores: np.ndarray, labels: np.ndarray) -> float:
    """AUROC by the rank (Mann–Whitney) formula; ties count one half. ``labels`` 1 = positive."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels, dtype=bool)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = stats.rankdata(s)
    return float((r[y].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def _weighted_auc(sorted_scores: np.ndarray, y_sorted: np.ndarray, w: np.ndarray) -> np.ndarray:
    """AUROC for each row of bootstrap weights ``w`` (b × n), scores pre-sorted ascending.

    AUC = Σ_pos w_i (W_neg below s_i + ½ W_neg tied with s_i) / (W_pos W_neg).
    """
    # group tied scores
    boundaries = np.r_[0, np.nonzero(np.diff(sorted_scores))[0] + 1]
    wneg = np.where(y_sorted, 0.0, w)
    wpos = np.where(y_sorted, w, 0.0)
    gneg = np.add.reduceat(wneg, boundaries, axis=1)
    gpos = np.add.reduceat(wpos, boundaries, axis=1)
    below = np.cumsum(gneg, axis=1) - gneg
    num = (gpos * (below + 0.5 * gneg)).sum(axis=1)
    den = gpos.sum(axis=1) * gneg.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def paired_bootstrap_auroc_delta(
    score_base: np.ndarray,
    score_adapt: np.ndarray,
    labels: np.ndarray,
    strata: np.ndarray | None,
    iterations: int,
    rng: np.random.Generator,
    batch: int = 250,
) -> dict[str, float]:
    """Paired bootstrap of AUROC(adapted) − AUROC(base) on the same variants.

    Variants are resampled with replacement within each stratum (population × class), and both
    models are scored on the same resample, so the variance they share cancels (brief §5.4b).
    """
    sb = np.asarray(score_base, dtype=float)
    sa = np.asarray(score_adapt, dtype=float)
    y = np.asarray(labels, dtype=bool)
    n = y.size
    st = np.zeros(n, dtype=np.int64) if strata is None else np.asarray(strata, dtype=np.int64)
    groups = st * 2 + y.astype(np.int64)
    members = [np.nonzero(groups == g)[0] for g in np.unique(groups)]
    ob = np.argsort(sb, kind="stable")
    oa = np.argsort(sa, kind="stable")
    deltas = []
    done = 0
    while done < iterations:
        b = min(batch, iterations - done)
        w = np.zeros((b, n))
        for idx in members:
            w[:, idx] = rng.multinomial(idx.size, np.full(idx.size, 1.0 / idx.size), size=b)
        auc_b = _weighted_auc(sb[ob], y[ob], w[:, ob])
        auc_a = _weighted_auc(sa[oa], y[oa], w[:, oa])
        deltas.append(auc_a - auc_b)
        done += b
    d = np.concatenate(deltas)
    return {
        "delta_observed": auroc(sa, y) - auroc(sb, y),
        "delta_se": float(np.std(d, ddof=1)),
        "delta_ci95_low": float(np.percentile(d, 2.5)),
        "delta_ci95_high": float(np.percentile(d, 97.5)),
        "iterations": int(iterations),
    }


def simulate_binormal_scores(
    n_pos: int, n_neg: int, auc: float, rho: float, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two models' scores on the same variants under an equal-variance binormal model.

    Both models have true AUROC ``auc`` (Δ = 0); their scores correlate with ``rho`` within
    class. AUC = Φ(μ/√2), so μ = √2·Φ⁻¹(AUC). Stand-in until real model scores exist
    (ASSUMPTIONS.md A-034).
    """
    mu = np.sqrt(2.0) * stats.norm.ppf(auc)
    cov = np.array([[1.0, rho], [rho, 1.0]])
    neg = rng.multivariate_normal([0.0, 0.0], cov, size=n_neg)
    pos = rng.multivariate_normal([mu, mu], cov, size=n_pos)
    both = np.vstack([pos, neg])
    y = np.r_[np.ones(n_pos, bool), np.zeros(n_neg, bool)]
    return both[:, 0], both[:, 1], y


def margin_verdict(
    margin: float, se_paired: float, n_pos: int, n_neg: int, alpha_one_sided: float = 0.025, power: float = 0.80
) -> dict[str, object]:
    """Is a non-inferiority margin resolvable?

    Resolvable means that with true Δ = 0 the lower confidence bound on Δ clears −margin with
    the stated power: margin ≥ (z_{1−α} + z_power)·SE = 2.80·SE at one-sided 2.5% and 80%
    (ASSUMPTIONS.md A-035).
    """
    k = float(stats.norm.ppf(1 - alpha_one_sided) + stats.norm.ppf(power))
    needed_se = margin / k
    ok = bool(se_paired <= needed_se)
    text = (
        f"a margin of {margin:g} {'is' if ok else 'is not'} resolvable at n = {n_pos + n_neg:,} "
        f"({n_pos:,} positives / {n_neg:,} negatives), paired SE = {se_paired:.4f} "
        f"(needs SE ≤ {needed_se:.4f})"
    )
    return {
        "margin": margin,
        "resolvable": ok,
        "paired_se": se_paired,
        "se_needed": needed_se,
        "multiplier": k,
        "verdict": text,
    }


# --------------------------------------------------------------------------------------------
# §5.5 held-out sizing
# --------------------------------------------------------------------------------------------


def repetition_factor(
    tokens_per_population: float, n_train_remaining: float, usable_genome_bases: float, context_length: float
) -> float:
    """tokens_per_population / (n_train_remaining × usable_genome_bases / context_length).

    The brief's formula, implemented exactly (see ASSUMPTIONS.md A-038 on its units).
    Infinite when nobody is left to train on.
    """
    if n_train_remaining <= 0:
        return float("inf")
    return float(tokens_per_population / (n_train_remaining * usable_genome_bases / context_length))


def genome_passes(tokens_per_population: float, n_train_remaining: float, usable_genome_bases: float, ploidy: int = 2) -> float:
    """Diagnostic companion to the repetition factor: tokens / (people × bases × ploidy).

    How many times each training haplotype base is seen, if every token is one base.
    """
    if n_train_remaining <= 0:
        return float("inf")
    return float(tokens_per_population / (n_train_remaining * usable_genome_bases * ploidy))


@dataclass(frozen=True)
class Population:
    name: str
    region: str
    n_total: int
    n_unrelated: int


HOLDOUT_RULES = ("fixed_fraction", "fixed_count", "power_based", "hybrid")


def pooling_strata(pops: Sequence[Population], n_required: int) -> list[dict[str, object]]:
    """Group under-powered populations by region until each stratum has ≥ 2·n_required unrelated.

    Within a region, under-powered populations are taken smallest first and added to the
    current stratum until it clears the requirement; a remainder that cannot clear it is
    merged into the region's last stratum. If the whole region's under-powered total is below
    the requirement, it forms one stratum flagged ``powered = False`` (ASSUMPTIONS.md A-040).
    Powered populations stand alone and are not listed.
    """
    need = 2 * n_required
    out: list[dict[str, object]] = []
    by_region: dict[str, list[Population]] = {}
    for p in pops:
        if p.n_unrelated < need:
            by_region.setdefault(p.region, []).append(p)
    for region in sorted(by_region):
        members = sorted(by_region[region], key=lambda p: (p.n_unrelated, p.name))
        strata: list[list[Population]] = []
        cur: list[Population] = []
        for p in members:
            cur.append(p)
            if sum(x.n_unrelated for x in cur) >= need:
                strata.append(cur)
                cur = []
        if cur:
            if strata:
                strata[-1].extend(cur)
            else:
                strata.append(cur)
        for i, s in enumerate(strata, 1):
            total = sum(x.n_unrelated for x in s)
            out.append(
                {
                    "stratum": f"{region}-{i}",
                    "region": region,
                    "populations": ",".join(x.name for x in s),
                    "n_populations": len(s),
                    "n_unrelated": total,
                    "n_required_per_side": n_required,
                    "powered": total >= need,
                    "holdout_per_population": _split_evenly(n_required, s),
                }
            )
    return out


def _split_evenly(total: int, members: Sequence[Population]) -> str:
    """Allocate a stratum's ``total`` held-out people across its populations, proportional to size."""
    sizes = np.array([m.n_unrelated for m in members], dtype=float)
    if sizes.sum() <= 0:
        return ",".join(f"{m.name}:0" for m in members)
    raw = total * sizes / sizes.sum()
    alloc = np.floor(raw).astype(int)
    # largest remainders, ties by name order, so the sum is exactly `total`
    order = sorted(range(len(members)), key=lambda i: (-(raw[i] - alloc[i]), members[i].name))
    for i in order[: max(0, min(total, int(sizes.sum())) - int(alloc.sum()))]:
        alloc[i] += 1
    alloc = np.minimum(alloc, sizes.astype(int) // 2)  # never take more than half a population
    return ",".join(f"{m.name}:{int(a)}" for m, a in zip(members, alloc))


def holdout_table(
    pops: Sequence[Population],
    n_required: int,
    fixed_fraction: float,
    fixed_count: int,
    train_pool: str,
    tokens_per_population: float,
    usable_genome_bases: float,
    context_length: float,
    context_length_sensitivity: Iterable[float] = (),
) -> list[dict[str, object]]:
    """One row per population × held-out rule (brief §5.5).

    Rules:
    - ``fixed_fraction``: round(fraction × n_unrelated).
    - ``fixed_count``: min(count, ⌊n_unrelated / 2⌋).
    - ``power_based``: n_required if the population can supply 2·n_required unrelated, else 0
      (it cannot be tested on its own; see the pooling table).
    - ``hybrid``: power_based where powered; otherwise the population's share of its pooled
      stratum's requirement.

    ``train_pool`` = ``total`` or ``unrelated``: who is left to train on.
    """
    strata = pooling_strata(pops, n_required)
    share: dict[str, int] = {}
    for s in strata:
        for item in str(s["holdout_per_population"]).split(","):
            name, val = item.rsplit(":", 1)
            share[name] = int(val)
    rows = []
    for p in sorted(pops, key=lambda x: (x.region, x.name)):
        powered = p.n_unrelated >= 2 * n_required
        rec = {
            "fixed_fraction": int(round(fixed_fraction * p.n_unrelated)),
            "fixed_count": int(min(fixed_count, p.n_unrelated // 2)),
            "power_based": int(n_required if powered else 0),
            "hybrid": int(n_required if powered else share.get(p.name, 0)),
        }
        pool = p.n_total if train_pool == "total" else p.n_unrelated
        for rule in HOLDOUT_RULES:
            h = rec[rule]
            remaining = max(0, pool - h)
            per_side = min(h, p.n_unrelated - h)
            row = {
                "population": p.name,
                "region": p.region,
                "n_total": p.n_total,
                "n_unrelated": p.n_unrelated,
                "n_holdout_required": n_required,
                "t3_powered": powered,
                "rule": rule,
                "n_holdout_recommended": h,
                "n_train_remaining": remaining,
                "repetition_factor": repetition_factor(tokens_per_population, remaining, usable_genome_bases, context_length),
                "genome_passes_per_haplotype": genome_passes(tokens_per_population, remaining, usable_genome_bases),
                "auc_upper_bound_at_recommended": float(auc_upper_bound(per_side)) if per_side > 0 else float("nan"),
            }
            for ctx in context_length_sensitivity:
                row[f"repetition_factor_ctx{int(ctx)}"] = repetition_factor(
                    tokens_per_population, remaining, usable_genome_bases, ctx
                )
            rows.append(row)
    return rows


def existing_holdout_assessment(
    held_out: Mapping[str, int],
    pops: Sequence[Population],
    threshold: float,
    confidence: float = 0.95,
    two_sided: bool = False,
) -> list[dict[str, object]]:
    """Evaluate a held-out list that has already been drawn: can T3 pass, per population?

    The retained (member) side is capped at the same n as the held-out side.
    """
    z = z_for(confidence, two_sided)
    known = {p.name: p for p in pops}
    rows = []
    for name in sorted(set(held_out) | set(known)):
        h = int(held_out.get(name, 0))
        p = known.get(name)
        avail = (p.n_unrelated - h) if p else 0
        per_side = min(h, max(avail, 0)) if p else h
        se = float(null_auc_se(per_side)) if per_side > 0 else float("nan")
        ub = min(1.0, 0.5 + z * se) if per_side > 0 else float("nan")
        rows.append(
            {
                "population": name,
                "region": p.region if p else "",
                "n_total": p.n_total if p else 0,
                "n_unrelated": p.n_unrelated if p else 0,
                "n_held_out": h,
                "n_per_side_testable": per_side,
                "null_auc_se": se,
                "auc_upper_bound": ub,
                "t3_can_pass": bool(per_side > 0 and ub < threshold),
                "in_panel": p is not None,
            }
        )
    return rows
