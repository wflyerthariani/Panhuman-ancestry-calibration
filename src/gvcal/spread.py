"""Spread statistics, their null distribution, and power to detect a spread reduction.

Pure functions: arrays and numbers in, arrays and numbers out. No file or network I/O
(brief §4, §6.5). Fractions are handled as proportions internally; tables convert to
percentage points (pp) at the edge (``PP = 100``).

Brief sections implemented here: §5.1 (statistics), §5.2 (null), §5.3 (minimum detectable
effect, paired design) and the §7.1 fitting search.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Iterable, Mapping, Sequence

import numpy as np
from scipy import integrate, stats

PP = 100.0
STATISTICS: tuple[str, ...] = ("max_min", "sd", "iqr")
SUMMARIES: tuple[str, ...] = ("mean", "median", "p95", "p99")


# --------------------------------------------------------------------------------------------
# §5.1 spread statistics
# --------------------------------------------------------------------------------------------


def _weighted_percentile(f: np.ndarray, w: np.ndarray, q: float) -> np.ndarray:
    """Weighted percentile along the last axis, midpoint (Hazen) plotting positions.

    With equal weights this equals ``np.percentile(..., method="hazen")``. The unweighted
    statistics use numpy's default (linear) method; see ASSUMPTIONS.md A-027.
    """
    order = np.argsort(f, axis=-1, kind="stable")
    fs = np.take_along_axis(f, order, axis=-1)
    ws = np.take_along_axis(np.broadcast_to(w, f.shape), order, axis=-1)
    cw = np.cumsum(ws, axis=-1)
    total = cw[..., -1:]
    pos = (cw - 0.5 * ws) / total  # plotting position of each sorted value
    target = q / 100.0
    # index of the first position >= target, clipped to [1, K-1] for interpolation
    k = fs.shape[-1]
    idx = np.clip((pos < target).sum(axis=-1, keepdims=True), 1, k - 1)
    lo_p = np.take_along_axis(pos, idx - 1, axis=-1)
    hi_p = np.take_along_axis(pos, idx, axis=-1)
    lo_v = np.take_along_axis(fs, idx - 1, axis=-1)
    hi_v = np.take_along_axis(fs, idx, axis=-1)
    frac = np.clip((target - lo_p) / np.where(hi_p > lo_p, hi_p - lo_p, 1.0), 0.0, 1.0)
    return (lo_v + frac * (hi_v - lo_v))[..., 0]


def spread_stats(f: np.ndarray, weights: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """``max_min``, ``sd`` (population SD, ddof=0) and ``iqr`` over the last axis of ``f``.

    ``f`` is ``(K,)`` or ``(B, K)``: per-population damaging fractions. With ``weights``
    (normally the per-population variant counts) ``sd`` and ``iqr`` are weighted. ``max_min``
    has no natural weighted form and is returned unchanged (ASSUMPTIONS.md A-026).
    """
    f = np.asarray(f, dtype=float)
    if f.shape[-1] < 2:
        nan = np.full(f.shape[:-1], np.nan)
        return {"max_min": nan, "sd": nan, "iqr": nan}
    out = {"max_min": f.max(axis=-1) - f.min(axis=-1)}
    if weights is None:
        out["sd"] = f.std(axis=-1)
        q75, q25 = np.percentile(f, [75, 25], axis=-1)
        out["iqr"] = q75 - q25
    else:
        w = np.asarray(weights, dtype=float)
        if w.shape[-1] != f.shape[-1] or np.any(w < 0) or not np.any(w > 0):
            raise ValueError("weights must be non-negative, one per population, not all zero")
        wn = w / w.sum(axis=-1, keepdims=True)
        mean = (f * wn).sum(axis=-1, keepdims=True)
        out["sd"] = np.sqrt((wn * (f - mean) ** 2).sum(axis=-1))
        out["iqr"] = _weighted_percentile(f, w, 75) - _weighted_percentile(f, w, 25)
    return out


def summarize(samples: np.ndarray) -> dict[str, float]:
    """Mean, median, 95th and 99th percentile of a simulated distribution."""
    s = np.asarray(samples, dtype=float)
    return {
        "mean": float(s.mean()),
        "median": float(np.median(s)),
        "p95": float(np.percentile(s, 95)),
        "p99": float(np.percentile(s, 99)),
    }


@lru_cache(maxsize=None)
def expected_range_sd(k: int) -> float:
    """Expected range of ``k`` iid standard normals, d_k (d_14 = 3.407, d_78 = 4.835)."""
    if k < 2:
        return 0.0
    integrand = lambda x: 1.0 - stats.norm.cdf(x) ** k - stats.norm.sf(x) ** k  # noqa: E731
    return float(integrate.quad(integrand, -12, 12, limit=200)[0])


# --------------------------------------------------------------------------------------------
# §5.2 null distribution
# --------------------------------------------------------------------------------------------


def _check_counts(n: Sequence[int] | np.ndarray) -> np.ndarray:
    n = np.asarray(n, dtype=np.int64)
    if n.ndim != 1:
        raise ValueError("counts must be one-dimensional (one per population)")
    if np.any(n <= 0):
        raise ValueError("every population needs at least one labelled variant; drop zeros first")
    return n


def simulate_null(
    n: Sequence[int] | np.ndarray,
    p: float,
    iterations: int,
    rng: np.random.Generator,
    weighted: bool = False,
) -> dict[str, np.ndarray]:
    """Spread of ``K`` binomial fractions with a common rate ``p``: no ancestry effect.

    One vectorised draw of shape ``(iterations, K)``; no Python loop over iterations.
    Returns arrays of length ``iterations`` for each statistic, as proportions.
    """
    n = _check_counts(n)
    if not 0.0 < p < 1.0:
        raise ValueError(f"pooled damaging rate p must be in (0, 1), got {p}")
    d = rng.binomial(n, p, size=(int(iterations), n.size))
    f = d / n
    return spread_stats(f, weights=n if weighted else None)


@dataclass(frozen=True)
class NullSummary:
    """Summary of one null simulation, in percentage points."""

    label: str
    k: int
    n_min: int
    n_median: float
    n_max: int
    n_total: int
    p: float
    iterations: int
    weighted: bool
    values: Mapping[str, Mapping[str, float]]  # statistic -> summary -> pp

    def row(self) -> dict[str, object]:
        out: dict[str, object] = {
            "configuration": self.label,
            "weighted": self.weighted,
            "k_populations": self.k,
            "n_min": self.n_min,
            "n_median": self.n_median,
            "n_max": self.n_max,
            "n_total": self.n_total,
            "p_pooled": self.p,
            "iterations": self.iterations,
        }
        for stat in STATISTICS:
            for summ in SUMMARIES:
                out[f"{stat}_{summ}_pp"] = self.values[stat][summ]
        return out


def null_summary(
    label: str,
    n: Sequence[int] | np.ndarray,
    p: float,
    iterations: int,
    rng: np.random.Generator,
    weighted: bool = False,
) -> NullSummary:
    n = _check_counts(n)
    sims = simulate_null(n, p, iterations, rng, weighted=weighted)
    values = {s: {k: v * PP for k, v in summarize(sims[s]).items()} for s in STATISTICS}
    return NullSummary(
        label=label,
        k=int(n.size),
        n_min=int(n.min()),
        n_median=float(np.median(n)),
        n_max=int(n.max()),
        n_total=int(n.sum()),
        p=float(p),
        iterations=int(iterations),
        weighted=weighted,
        values=values,
    )


def largest_k(counts: Mapping[str, int], k: int) -> dict[str, int]:
    """The ``k`` populations with the most labelled variants (ties broken by name)."""
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return dict(ranked[:k])


def default_cutoffs(counts: Iterable[int], steps: int = 25) -> list[int]:
    """Cutoff grid for the sweep: 0 plus log-spaced values between the smallest and largest count."""
    c = np.asarray([x for x in counts if x > 0], dtype=float)
    if c.size == 0:
        return [0]
    lo, hi = max(1.0, c.min()), c.max()
    grid = np.unique(np.round(np.geomspace(lo, hi, steps)).astype(int))
    return [0] + [int(x) for x in grid]


def cutoff_sweep(
    counts: Mapping[str, int],
    p: float,
    cutoffs: Sequence[int],
    iterations: int,
    seed_stream,
    min_k: int = 2,
) -> list[dict[str, object]]:
    """Null floor as populations below a minimum labelled-variant count are excluded.

    ``seed_stream(label)`` returns a generator; each cutoff gets its own stream so that the
    sweep does not depend on the grid's order.
    """
    rows = []
    for c in sorted(set(int(x) for x in cutoffs)):
        kept = {k: v for k, v in counts.items() if v >= c and v > 0}
        row: dict[str, object] = {
            "min_labelled_variants": c,
            "k_populations": len(kept),
            "populations_excluded": len([v for v in counts.values() if v < c or v <= 0]),
        }
        if len(kept) < min_k:
            for stat in STATISTICS:
                row[f"{stat}_p95_pp"] = float("nan")
                row[f"{stat}_mean_pp"] = float("nan")
            row["note"] = f"fewer than {min_k} populations remain"
        else:
            s = null_summary(f"cutoff>={c}", list(kept.values()), p, iterations, seed_stream(f"cutoff/{c}"))
            for stat in STATISTICS:
                row[f"{stat}_p95_pp"] = s.values[stat]["p95"]
                row[f"{stat}_mean_pp"] = s.values[stat]["mean"]
            row["note"] = ""
        rows.append(row)
    return rows


def observed_spread(
    n_labelled: Sequence[int] | np.ndarray, n_damaging: Sequence[int] | np.ndarray
) -> dict[str, float]:
    """Observed spread (pp) of per-population damaging fractions, unweighted and weighted."""
    n = _check_counts(n_labelled)
    d = np.asarray(n_damaging, dtype=float)
    f = d / n
    un = spread_stats(f)
    wt = spread_stats(f, weights=n)
    out = {f"{k}_pp": float(v) * PP for k, v in un.items()}
    out.update({f"{k}_weighted_pp": float(v) * PP for k, v in wt.items()})
    out["pooled_rate"] = float(d.sum() / n.sum())
    out["min_fraction_pp"] = float(f.min()) * PP
    out["max_fraction_pp"] = float(f.max()) * PP
    return out


def empirical_p_value(observed: float, null_samples: np.ndarray) -> float:
    """One-sided Monte Carlo p-value, (1 + #{null >= obs}) / (1 + B)."""
    s = np.asarray(null_samples)
    return float((1 + np.sum(s >= observed)) / (1 + s.size))


# --------------------------------------------------------------------------------------------
# §5.3 minimum detectable effect (paired design)
# --------------------------------------------------------------------------------------------


def true_rates(k: int, p: float, spread: float, rng: np.random.Generator | None = None) -> np.ndarray:
    """``k`` true per-population rates with mean ``p`` and max−min exactly ``spread``.

    Evenly spaced from ``p − spread/2`` to ``p + spread/2``. With ``rng`` the assignment of
    rates to populations is a random permutation, so the extreme rates do not always land on
    the largest (or smallest) populations (ASSUMPTIONS.md A-031).
    """
    if k < 2:
        return np.full(k, p)
    r = np.linspace(p - spread / 2.0, p + spread / 2.0, k)
    if r.min() <= 0 or r.max() >= 1:
        raise ValueError(f"spread {spread} around p={p} leaves (0, 1)")
    if rng is not None:
        r = r[rng.permutation(k)]
    return r


def joint_cells(p_base: np.ndarray, p_adapt: np.ndarray, rho: float) -> np.ndarray:
    """Cell probabilities (p11, p10, p01, p00) of two binary calls with correlation ``rho``.

    1 = called damaging; first index = base model, second = adapted model. ``rho`` is the
    phi coefficient. It is clipped to the feasible range for the given marginals.
    """
    pb, pa = np.asarray(p_base, float), np.asarray(p_adapt, float)
    p11 = pb * pa + rho * np.sqrt(pb * (1 - pb) * pa * (1 - pa))
    p11 = np.clip(p11, np.maximum(0.0, pb + pa - 1.0), np.minimum(pb, pa))
    p10 = pb - p11
    p01 = pa - p11
    p00 = 1.0 - p11 - p10 - p01
    return np.stack([p11, p10, p01, p00], axis=-1)


def draw_paired(
    n: np.ndarray, cells: np.ndarray, iterations: int, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray]:
    """Draw per-population paired call counts; return (f_base, f_adapt), each ``(B, K)``.

    Multinomial(n_i, cells_i) drawn as three conditional binomials (exactly equivalent, and
    vectorised). This is also exactly the stratified paired bootstrap of binary calls:
    resampling n_i variants with replacement within population i and keeping each variant's
    (base, adapted) pair is a multinomial draw over the four joint-call cells.
    """
    n = _check_counts(n)
    c = np.clip(np.asarray(cells, float), 0.0, 1.0)
    size = (int(iterations), n.size)
    n11 = rng.binomial(n, c[:, 0], size=size)
    rem = n - n11
    q10 = np.divide(c[:, 1], 1.0 - c[:, 0], out=np.zeros(n.size), where=(1.0 - c[:, 0]) > 0)
    n10 = rng.binomial(rem, np.clip(q10, 0, 1))
    rem = rem - n10
    denom = 1.0 - c[:, 0] - c[:, 1]
    q01 = np.divide(c[:, 2], denom, out=np.zeros(n.size), where=denom > 0)
    n01 = rng.binomial(rem, np.clip(q01, 0, 1))
    f_base = (n11 + n10) / n
    f_adapt = (n11 + n01) / n
    return f_base, f_adapt


def paired_reduction(
    n: np.ndarray,
    cells: np.ndarray,
    iterations: int,
    rng: np.random.Generator,
    statistic: str = "max_min",
    weighted: bool = False,
) -> np.ndarray:
    """Observed spread reduction, spread(base) − spread(adapted), for each replicate (proportion)."""
    fb, fa = draw_paired(n, cells, iterations, rng)
    w = np.asarray(n) if weighted else None
    return spread_stats(fb, w)[statistic] - spread_stats(fa, w)[statistic]


@dataclass
class PowerCurve:
    """Power to detect a true spread reduction Δ, with the derivation inputs."""

    statistic: str
    rho: float
    baseline_spread_pp: float
    p: float
    k: int
    n_total: int
    iterations: int
    criterion_paired_pp: float  # 95th pct of the paired reduction under Δ = 0
    criterion_floor_pp: float  # 95th pct of the single-model null spread (brief's literal wording)
    deltas_pp: np.ndarray = field(repr=False)
    power_paired: np.ndarray = field(repr=False)
    power_floor: np.ndarray = field(repr=False)
    target: float = 0.80

    @staticmethod
    def _first_crossing(deltas: np.ndarray, power: np.ndarray, target: float) -> float:
        hit = np.nonzero(power >= target)[0]
        return float(deltas[hit[0]]) if hit.size else float("nan")

    @property
    def min_effect_pp(self) -> float:
        """Smallest Δ on the grid with power ≥ target against the paired criterion (primary)."""
        return self._first_crossing(self.deltas_pp, self.power_paired, self.target)

    @property
    def min_effect_floor_pp(self) -> float:
        """Same, against the single-model null floor (the brief's literal reading; secondary)."""
        return self._first_crossing(self.deltas_pp, self.power_floor, self.target)

    def rows(self) -> list[dict[str, object]]:
        return [
            {
                "statistic": self.statistic,
                "rho_calls": self.rho,
                "baseline_spread_pp": self.baseline_spread_pp,
                "delta_pp": float(d),
                "true_adapted_spread_pp": self.baseline_spread_pp - float(d),
                "power_paired_criterion": float(pp),
                "power_floor_criterion": float(pf),
                "criterion_paired_pp": self.criterion_paired_pp,
                "criterion_floor_pp": self.criterion_floor_pp,
                "k_populations": self.k,
                "n_total": self.n_total,
                "p_pooled": self.p,
                "iterations": self.iterations,
            }
            for d, pp, pf in zip(self.deltas_pp, self.power_paired, self.power_floor)
        ]


def power_curve(
    n: Sequence[int] | np.ndarray,
    p: float,
    baseline_spread_pp: float,
    deltas_pp: Sequence[float],
    rho: float,
    iterations: int,
    seed_stream,
    statistic: str = "max_min",
    alpha: float = 0.05,
    target: float = 0.80,
) -> PowerCurve:
    """Power of the paired Gate B comparison, simulated directly under the alternative.

    Model (ASSUMPTIONS.md A-030, A-031): the base model's true per-population rates have
    max−min ``baseline_spread_pp`` around ``p``; the adapted model's true rates are the base
    rates shrunk toward ``p`` so that their spread is ``baseline − Δ``. Each variant's two calls
    are correlated with phi coefficient ``rho``. A replicate "detects" the reduction when the
    observed reduction exceeds the (1 − alpha) quantile of the observed reduction under Δ = 0.

    The same random stream is used for every Δ (common random numbers), which keeps the
    curve smooth and monotone up to Monte Carlo error.
    """
    n = _check_counts(n)
    k = n.size
    s0 = baseline_spread_pp / PP
    base = true_rates(k, p, s0, seed_stream("assignment"))
    null_cells = joint_cells(base, base, rho)
    d0 = paired_reduction(n, null_cells, iterations, seed_stream("delta0"), statistic)
    crit = float(np.quantile(d0, 1 - alpha))
    floor = float(np.quantile(simulate_null(n, p, iterations, seed_stream("floor"))[statistic], 1 - alpha))
    deltas = np.asarray(deltas_pp, dtype=float)
    pw_paired, pw_floor = [], []
    for d in deltas:
        shrink = max(0.0, (baseline_spread_pp - d) / baseline_spread_pp) if baseline_spread_pp > 0 else 0.0
        adapt = p + (base - p) * shrink
        red = paired_reduction(n, joint_cells(base, adapt, rho), iterations, seed_stream("alt"), statistic)
        pw_paired.append(float(np.mean(red > crit)))
        pw_floor.append(float(np.mean(red > floor)))
    return PowerCurve(
        statistic=statistic,
        rho=rho,
        baseline_spread_pp=baseline_spread_pp,
        p=p,
        k=k,
        n_total=int(n.sum()),
        iterations=int(iterations),
        criterion_paired_pp=crit * PP,
        criterion_floor_pp=floor * PP,
        deltas_pp=deltas,
        power_paired=np.asarray(pw_paired),
        power_floor=np.asarray(pw_floor),
        target=target,
    )


def paired_bootstrap_spread_reduction(
    pop_index: np.ndarray,
    call_base: np.ndarray,
    call_adapt: np.ndarray,
    k: int,
    iterations: int,
    rng: np.random.Generator,
    statistic: str = "max_min",
) -> dict[str, float]:
    """Paired bootstrap of spread(base) − spread(adapted) on real per-variant calls.

    Resamples variants with replacement *within each population* and recomputes both models'
    spreads on the same resample (brief §5.3). For binary calls this equals a multinomial draw
    over each population's four joint-call cells, which is how it is computed.
    """
    pop_index = np.asarray(pop_index, dtype=np.int64)
    b = np.asarray(call_base, dtype=bool)
    a = np.asarray(call_adapt, dtype=bool)
    n = np.bincount(pop_index, minlength=k)
    keep = n > 0
    cells = np.zeros((k, 4))
    for j, (bb, aa) in enumerate(((1, 1), (1, 0), (0, 1), (0, 0))):
        cells[:, j] = np.bincount(pop_index, weights=((b == bb) & (a == aa)).astype(float), minlength=k)
    cells = cells[keep] / n[keep, None]
    nk = n[keep]
    fb_obs = cells[:, 0] + cells[:, 1]
    fa_obs = cells[:, 0] + cells[:, 2]
    obs = float(spread_stats(fb_obs)[statistic] - spread_stats(fa_obs)[statistic])
    red = paired_reduction(nk, cells, iterations, rng, statistic)
    return {
        "observed_reduction_pp": obs * PP,
        "bootstrap_se_pp": float(red.std(ddof=1)) * PP,
        "ci95_low_pp": float(np.percentile(red, 2.5)) * PP,
        "ci95_high_pp": float(np.percentile(red, 97.5)) * PP,
        "k_populations": int(keep.sum()),
        "n_variants": int(n.sum()),
    }


# --------------------------------------------------------------------------------------------
# §7.1 fitting search: which statistic did the published noise-floor table use?
# --------------------------------------------------------------------------------------------

PUBLISHED_N = (500, 1_000, 2_000, 5_000, 10_000, 50_000)
PUBLISHED_FLOOR_PP = (6.57, 4.67, 3.29, 2.08, 1.47, 0.65)

# The same table in its source document (gv-foundation-model docs/GATE_B_PROTOCOL.md §2, read
# 27 Nov 2026) carries two more columns. They are used as independent checks only.
SOURCE_DOC_P95_14_PP = (9.00, 6.50, 4.55, 2.92, 2.06, 0.91)
SOURCE_DOC_MEAN_8_PP = (5.52, 3.93, 2.77, 1.75, 1.23, 0.55)
SOURCE_DOC_P95_8_PP = (8.40, 5.90, 4.15, 2.62, 1.84, 0.83)

FIT_STATISTICS = ("max_min", "sd", "iqr", "sd_x_dk")
FIT_SUMMARIES = ("mean", "median", "p95")


@dataclass(frozen=True)
class FitCandidate:
    """One candidate definition of the published statistic, and how well it reproduces the table."""

    statistic: str  # max_min | sd | iqr | sd_x_dk (sd × expected range of K normals)
    summary: str  # mean | median | p95
    k: int
    p: float  # the damaging rate used for ``predicted_pp``
    predicted_pp: tuple[float, ...]
    rel_residuals: tuple[float, ...]
    feasible: bool = True  # False when no p in (0, 1) can reach the published scale

    @property
    def max_abs_rel(self) -> float:
        return float(np.max(np.abs(self.rel_residuals))) if self.feasible else float("inf")

    @property
    def rms_rel(self) -> float:
        return float(np.sqrt(np.mean(np.square(self.rel_residuals)))) if self.feasible else float("inf")


def _sim_stats(n: int, k: int, p: float, iterations: int, rng: np.random.Generator) -> dict[str, np.ndarray]:
    sims = simulate_null(np.full(k, n), p, iterations, rng)
    sims["sd_x_dk"] = sims["sd"] * expected_range_sd(k)
    return sims


def predict_table(
    statistic: str,
    summary: str,
    k: int,
    p: float,
    n_values: Sequence[int] = PUBLISHED_N,
    iterations: int = 10_000,
    seed: int = 20261127,
) -> tuple[float, ...]:
    """Predicted table entries (pp) for one candidate definition, equal n per group."""
    from .rng import stream

    out = []
    for n in n_values:
        sims = _sim_stats(int(n), int(k), float(p), iterations, stream(seed, "predict", k, round(p, 6), n))
        out.append(summarize(sims[statistic])[summary] * PP)
    return tuple(out)


def _candidate(stat, summ, k, p, pred, pub) -> FitCandidate:
    pred = np.asarray(pred, float)
    return FitCandidate(stat, summ, int(k), float(p), tuple(pred), tuple((pred - pub) / pub))


def fit_published_table(
    published_pp: Sequence[float] = PUBLISHED_FLOOR_PP,
    n_values: Sequence[int] = PUBLISHED_N,
    ks: Sequence[int] = tuple(range(10, 19)),
    statistics: Sequence[str] = FIT_STATISTICS,
    summaries: Sequence[str] = FIT_SUMMARIES,
    fixed_p: float | None = None,
    iterations: int = 10_000,
    seed: int = 20261127,
    p_reference: float = 0.25,
) -> list[FitCandidate]:
    """Search statistic × summary × K (× p) for the best fit to a published table.

    Every candidate statistic scales, to within Monte Carlo error, as sqrt(p(1−p)/n). The
    table's six values therefore fix one scale factor, and with p free almost every
    (statistic, summary, K) fits (VALIDATION.md). So, for each candidate:

    - ``fixed_p is None``: simulate once at ``p_reference``, solve the scale factor
      s = exp(mean(log(published / predicted))), convert it to the implied
      p(1 − p) = p_ref(1 − p_ref)·s², take the root p ≤ 0.5 (p and 1 − p give identical
      spreads), and re-simulate at that p to get the residuals. This replaces a grid over
      p ∈ [0.05, 0.95]: the same search, solved exactly and about 50× faster.
    - ``fixed_p`` given: simulate at that p, with no free parameter.

    Returns candidates sorted by max |relative residual|, then RMS.
    """
    from .rng import stream

    pub = np.asarray(published_pp, dtype=float)
    out: list[FitCandidate] = []
    for k in ks:
        p0 = p_reference if fixed_p is None else fixed_p
        per_n = [_sim_stats(int(n), int(k), p0, iterations, stream(seed, "fit", k, p0, n)) for n in n_values]
        base = {
            (st, sm): np.array([summarize(s[st])[sm] * PP for s in per_n]) for st in statistics for sm in summaries
        }
        for (st, sm), pred0 in base.items():
            if fixed_p is not None:
                out.append(_candidate(st, sm, k, fixed_p, pred0, pub))
                continue
            scale = float(np.exp(np.mean(np.log(pub / pred0))))
            v = p_reference * (1 - p_reference) * scale**2
            if v > 0.25:
                out.append(FitCandidate(st, sm, int(k), float("nan"), tuple(pred0 * scale), (np.inf,) * len(pub), False))
                continue
            p_star = float((1 - np.sqrt(1 - 4 * v)) / 2)
            sims = [_sim_stats(int(n), int(k), p_star, iterations, stream(seed, "refit", k, n)) for n in n_values]
            pred = np.array([summarize(s[st])[sm] * PP for s in sims])
            out.append(_candidate(st, sm, k, p_star, pred, pub))
    return sorted(out, key=lambda c: (c.max_abs_rel, c.rms_rel, c.statistic, c.summary, c.k))


@dataclass(frozen=True)
class JointFit:
    """A candidate scored against all four published columns at once (headline, p95, 8-group mean, 8-group p95)."""

    statistic: str
    summary: str
    k: int
    p: float
    residuals: Mapping[str, tuple[float, ...]]

    @property
    def max_abs_rel(self) -> float:
        return float(max(np.max(np.abs(v)) for v in self.residuals.values()))

    @property
    def rms_rel(self) -> float:
        allv = np.concatenate([np.asarray(v, float) for v in self.residuals.values()])
        return float(np.sqrt(np.mean(allv**2)))


def joint_fit(
    p: float = 0.25,
    ks: Sequence[int] = tuple(range(10, 19)),
    statistics: Sequence[str] = FIT_STATISTICS,
    summaries: Sequence[str] = ("mean", "median"),
    n_values: Sequence[int] = PUBLISHED_N,
    iterations: int = 10_000,
    seed: int = 20261127,
) -> list[JointFit]:
    """Score (statistic, summary, K) against every column of the source table at once.

    The headline column uses (statistic, summary, K); its parenthesised column must be the
    95th percentile of the *same* statistic and K; the 8-group columns must be the same
    statistic and summary at K = 8. A definition that fits the headline by moving p alone
    fails here, because the ratio of p95 to the centre depends on the statistic and K.
    """
    from .rng import stream

    cols = {
        "headline": np.asarray(PUBLISHED_FLOOR_PP),
        "p95": np.asarray(SOURCE_DOC_P95_14_PP),
        "k8_centre": np.asarray(SOURCE_DOC_MEAN_8_PP),
        "k8_p95": np.asarray(SOURCE_DOC_P95_8_PP),
    }

    def sims_for(k):
        return [_sim_stats(int(n), int(k), p, iterations, stream(seed, "joint", k, n)) for n in n_values]

    k8 = sims_for(8)
    out = []
    for k in ks:
        sk = sims_for(k)
        for st in statistics:
            for sm in summaries:
                pred = {
                    "headline": np.array([summarize(s[st])[sm] * PP for s in sk]),
                    "p95": np.array([summarize(s[st])["p95"] * PP for s in sk]),
                    "k8_centre": np.array([summarize(s[st])[sm] * PP for s in k8]),
                    "k8_p95": np.array([summarize(s[st])["p95"] * PP for s in k8]),
                }
                res = {c: tuple((pred[c] - cols[c]) / cols[c]) for c in cols}
                out.append(JointFit(st, sm, int(k), p, res))
    # worst column first (to 0.1%: the published values have two significant figures), then RMS over all columns
    return sorted(out, key=lambda c: (round(c.max_abs_rel, 3), c.rms_rel, c.statistic, c.summary, c.k))
