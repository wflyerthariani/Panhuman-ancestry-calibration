"""Turning the statistics into gate proposals (brief §6.7). Pure: numbers in, rows out.

Every proposal row carries its derivation inputs, so a reader can redo the arithmetic.
"""

from __future__ import annotations

import math
from typing import Sequence


def gate_a_tolerance(null_floor_95_pp: float, multiplier: float = 2.0, floor_pp: float = 1.0) -> float:
    """Gate A tolerance = max(multiplier × null_floor_95, floor_pp) (A-016)."""
    if math.isnan(null_floor_95_pp):
        return float("nan")
    return max(multiplier * null_floor_95_pp, floor_pp)


def gate_a_row(
    predictor: str,
    label_source: str | None,
    grouping: str,
    k: int,
    n_labelled_total: int,
    n_min: int,
    n_median: float,
    p: float,
    null_floor_95_pp: float,
    null_mean_pp: float,
    reproduced_pp: float | None,
    published_pp: float,
    multiplier: float,
    floor_pp: float,
    statistic: str,
    note: str = "",
) -> dict[str, object]:
    tol = gate_a_tolerance(null_floor_95_pp, multiplier, floor_pp)
    if reproduced_pp is None or (isinstance(reproduced_pp, float) and math.isnan(reproduced_pp)) or math.isnan(tol):
        diff = float("nan")
        verdict = "not evaluable"
    else:
        diff = reproduced_pp - published_pp
        verdict = "pass" if abs(diff) <= tol else "fail"
    return {
        "predictor": predictor,
        "label_source": label_source or "",
        "grouping": grouping,
        "statistic": statistic,
        "k_groups": k,
        "n_labelled_total": n_labelled_total,
        "n_min_per_group": n_min,
        "n_median_per_group": n_median,
        "p_pooled": p,
        "null_mean_pp": null_mean_pp,
        "null_floor_95_pp": null_floor_95_pp,
        "tolerance_rule": f"max({multiplier:g} x floor95, {floor_pp:g} pp)",
        "tolerance_pp": tol,
        "reproduced_spread_pp": reproduced_pp if reproduced_pp is not None else float("nan"),
        "published_spread_pp": published_pp,
        "difference_pp": diff,
        "verdict": verdict,
        "note": note,
    }


def gate_b_rows(
    min_effects: Sequence[dict[str, object]],
    margin_verdicts: Sequence[dict[str, object]],
) -> list[dict[str, object]]:
    """Gate B proposals: the minimum detectable spread reduction and the margin guidance."""
    rows = []
    for m in min_effects:
        rows.append(
            {
                "item": "3.3a min_effect_pp",
                "configuration": m.get("configuration"),
                "proposal": m.get("min_effect_pp"),
                "unit": "pp",
                "derivation": (
                    f"smallest true reduction with power >= {m.get('power_target')} (paired criterion, {m.get('statistic')}, "
                    f"rho_calls={m.get('rho_calls')}, baseline {m.get('baseline_spread_pp')} pp, K={m.get('k_populations')}, "
                    f"n_total={m.get('n_total')}, p={m.get('p_pooled')}, B={m.get('iterations')})"
                ),
            }
        )
    for v in margin_verdicts:
        rows.append(
            {
                "item": "3.3b accuracy_margin",
                "configuration": v.get("scope"),
                "proposal": "resolvable" if v.get("resolvable") else "not resolvable",
                "unit": f"AUROC margin {v.get('margin')}",
                "derivation": v.get("verdict"),
            }
        )
    return rows
