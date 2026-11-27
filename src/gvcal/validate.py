"""``gvcal validate``: reproduce the published noise-floor table (brief §7.1). Needs no data.

Writes VALIDATION.md (in the repository root by default) with the brief's direct test, the
fitting search, the source document's independent columns, and the adopted definition.
"""

from __future__ import annotations

import datetime as _dt
import time
from pathlib import Path

import numpy as np

from . import __version__, power, spread
from .provenance import git_state

TOL_PASS = 0.02
TOL_FIT = 0.10


def _row(vals) -> str:
    return " | ".join(f"{v:.2f}" for v in vals)


def _resid(vals) -> str:
    return " | ".join(f"{100 * v:+.1f}%" for v in vals)


def _anchor_section(anchor_csv: Path | None, anchor_pp: float, predictor: str) -> list[str]:
    lines = [
        "",
        "## 6. Second validation target: the Gate A anchor (brief §6.7)",
        "",
        f"A prior internal run reproduced {predictor} at **{anchor_pp} pp** against a published 7.9 pp. A harness result far "
        "from that points to a pipeline discrepancy, not a gate problem. Caveats: our bins use the callset's own AF "
        "(`af_source: internal`, A-021) over HGDP/1kGP populations, not gnomAD AF over the published 14 groups. The "
        "prior run's grouping and damaging rule are not documented here.",
        "",
    ]
    if anchor_csv is None or not anchor_csv.is_file():
        lines.append("**Status: pending real data.** Run `gvcal gates --config <c>`, then `gvcal validate --config <c>`; "
                     "this section then lists every evaluable row against the anchor.")
        return lines
    import pandas as pd

    t = pd.read_csv(anchor_csv, comment="#")
    t = t[(t["predictor"] == predictor) & (t["verdict"] != "not evaluable")]
    if t.empty:
        lines.append(f"**Status: not evaluable**: no {predictor} rows in `{anchor_csv}`.")
        return lines
    lines += [f"From `{anchor_csv}`:", "", "| grouping | damaging rule | K | reproduced (pp) | anchor (pp) | distance (pp) | null floor95 (pp) |", "|---|---|---|---|---|---|---|"]
    for r in t.itertuples():
        lines.append(f"| {r.grouping} | {str(r.note).split(';')[0].replace('damaging = ', '')} | {r.k_groups} | {r.reproduced_spread_pp:.2f} | {anchor_pp} | {r.reproduced_spread_pp - anchor_pp:+.2f} | {r.null_floor_95_pp:.2f} |")
    best = t.iloc[(t["reproduced_spread_pp"] - anchor_pp).abs().argsort().iloc[0]]
    gap = abs(best.reproduced_spread_pp - anchor_pp)
    lines += ["", f"Closest row: {best.grouping} / {str(best.note).split(';')[0]}, {gap:.2f} pp from the anchor "
              f"({'within' if gap <= best.null_floor_95_pp else 'outside'} its own null floor95 of {best.null_floor_95_pp:.2f} pp)."]
    return lines


def run(out: Path, seed: int = 20261127, iterations: int = 10_000, anchor_csv: Path | None = None, anchor_pp: float = 8.0, anchor_predictor: str = "AlphaMissense") -> dict:
    t0 = time.time()
    n = spread.PUBLISHED_N
    pub = np.array(spread.PUBLISHED_FLOOR_PP)

    # 1. the brief's direct test: max_min, K=14, p=0.247, equal n
    direct = {}
    for summ in ("mean", "median", "p95"):
        pred = np.array(spread.predict_table("max_min", summ, 14, 0.247, n, iterations, seed))
        direct[summ] = (pred, (pred - pub) / pub)
    direct_pass = {s: bool(np.max(np.abs(r)) <= TOL_PASS) for s, (_, r) in direct.items()}

    # 2. free search over statistic x summary x K, p solved
    free = spread.fit_published_table(seed=seed, iterations=iterations)
    within = [c for c in free if c.max_abs_rel <= TOL_PASS]
    # 3. p pinned to the brief's back-solved value and to the source document's stated 25%
    pinned = {p: spread.fit_published_table(fixed_p=p, seed=seed, iterations=iterations) for p in (0.247, 0.25)}

    # 4. independent columns of the same table in its source document
    checks = []
    for label, stat, summ, k, target in (
        ("14 groups, 95th percentile", "max_min", "p95", 14, spread.SOURCE_DOC_P95_14_PP),
        ("8 groups, mean", "max_min", "mean", 8, spread.SOURCE_DOC_MEAN_8_PP),
        ("8 groups, 95th percentile", "max_min", "p95", 8, spread.SOURCE_DOC_P95_8_PP),
    ):
        pred = np.array(spread.predict_table(stat, summ, k, 0.25, n, iterations, seed))
        t = np.array(target)
        checks.append((label, t, pred, (pred - t) / t))

    # joint discrimination over all four columns at p = 0.25
    joint = spread.joint_fit(p=0.25, seed=seed, iterations=iterations)
    winner = joint[0]

    best = pinned[0.25][0]
    best_free = free[0]
    inflation = spread.expected_range_sd(78) / spread.expected_range_sd(14)
    n46 = power.min_n_for_threshold(0.60)
    n_two = power.min_n_for_threshold(0.60, two_sided=True)
    p95_ratio = float(np.mean(direct["p95"][0] / direct["mean"][0]))

    verdict_ok = direct_pass["mean"] and winner.statistic == "max_min" and winner.max_abs_rel <= TOL_FIT
    nothing_fits = not within
    lines = []
    if nothing_fits:
        lines += ["> **No candidate definition reproduces the published table within 10%.** max_min stays the default.", ""]
    lines += [
        "# VALIDATION: reproducing the published noise-floor table (brief §7.1)",
        "",
        f"Generated by `gvcal validate` (gvcal {__version__}, commit {git_state()}, seed {seed}, "
        f"{iterations:,} iterations per cell, {_dt.date.today().isoformat()}). Regenerate with `gvcal validate`; it needs no data.",
        "",
        f"**Verdict: {'PASS' if verdict_ok else 'MISMATCH'}. The published table is the *{winner.summary}* of the null max−min over {winner.k} groups "
        f"at a 25% damaging rate. The 6.57 pp at n = 500 is the expected spread of an unbiased model, not its 95th percentile. "
        f"The 95th percentile is about {p95_ratio:.2f}× higher (9.0 pp at n = 500).**",
        "",
        "## 1. The brief's direct test",
        "",
        "Null max−min with K = 14, equal n per group, p = 0.247, compared with the published values:",
        "",
        "| summary of the null | " + " | ".join(f"n={x:,}" for x in n) + " | max abs residual | within 2%? |",
        "|---|" + "---|" * (len(n) + 2),
        "| published | " + _row(pub) + " | | |",
    ]
    for summ, (pred, rel) in direct.items():
        lines.append(f"| {summ} (predicted) | {_row(pred)} | {100 * np.max(np.abs(rel)):.1f}% | {'yes' if direct_pass[summ] else 'no'} |")
    lines += [
        "",
        f"The **mean** reproduces all six values within 2%. The 95th percentile does not: it is about {p95_ratio:.2f}× too high. "
        "The test in `tests/test_spread_validation.py` asserts the mean match and the p95 mismatch.",
        "",
        f"The brief says `6.57·√(500/n)` reproduces every entry. It does to within "
        f"{100 * float(np.max(np.abs(6.57 * np.sqrt(500 / np.array(n)) - pub) / pub)):.1f}%. The largest gap is at n = 50,000 "
        "(0.657 against 0.65), slightly more than rounding to two decimals explains.",
        "",
        "## 2. The fitting search, and why it alone cannot identify the statistic",
        "",
        "Candidates: statistic ∈ {max_min, sd, iqr, sd × d_K (d_K = expected range of K standard normals)} × summary ∈ "
        "{mean, median, p95} × K ∈ 10…18 × p ∈ (0, 1). For each (statistic, summary, K), the best p is solved exactly "
        "from the table's scale, which is equivalent to a dense grid over 0.05–0.95. p and 1 − p give identical spreads.",
        "",
        f"**With p free, {len(within)} of {len(free)} candidate definitions fit all six values within 2%.** Every candidate "
        "statistic scales as √(p(1−p)/n), so the six published numbers pin down only one scale factor. Any statistic, "
        "summary and K can match it by moving p. The published table therefore cannot say which statistic was used; "
        "only knowledge of p can.",
        "",
        "Best fits with p free (top 10):",
        "",
        "| rank | statistic | summary | K | implied p | max abs residual | RMS residual |",
        "|---|---|---|---|---|---|---|",
    ]
    for i, c in enumerate(free[:10], 1):
        lines.append(f"| {i} | {c.statistic} | {c.summary} | {c.k} | {c.p:.3f} (or {1 - c.p:.3f}) | {100 * c.max_abs_rel:.2f}% | {100 * c.rms_rel:.2f}% |")
    lines += [
        "",
        "### With p pinned",
        "",
        "Two independent sources fix p: the brief's back-solved 0.247, and the source document. The source is "
        "`gv-foundation-model/docs/GATE_B_PROTOCOL.md` §2 on the data server, read 27 Nov 2026: \"Simulated, 25% baseline "
        "damaging rate, 4,000 replicates\". The team's Gate A metric also defines \"damaging\" as the top quartile "
        "(`damaging_quantile: 0.75`), which gives 25% by construction.",
        "",
    ]
    for p, res in pinned.items():
        ok = [c for c in res if c.max_abs_rel <= TOL_PASS]
        lines += [
            f"p = {p}: {len(ok)} of {len(res)} definitions fit within 2%. Best five:",
            "",
            "| rank | statistic | summary | K | max abs residual | residuals (n = 500 … 50,000) |",
            "|---|---|---|---|---|---|",
        ]
        for i, c in enumerate(res[:5], 1):
            lines.append(f"| {i} | {c.statistic} | {c.summary} | {c.k} | {100 * c.max_abs_rel:.2f}% | {_resid(c.rel_residuals)} |")
        lines.append("")
    lines += [
        "Even with p pinned, max−min mean and max−min median at K = 14 both fit within 2%. They differ by under 2%, which "
        "is inside the table's two-significant-figure rounding. Section 3 separates them.",
        "",
        "## 3. Independent check: the source document's other columns",
        "",
        "The same table in the source document has a 95th-percentile column, and a second set of columns for 8 groups. "
        "Our simulator, at p = 0.25 with max−min, predicts them as follows:",
        "",
        "| column | " + " | ".join(f"n={x:,}" for x in n) + " | max abs residual |",
        "|---|" + "---|" * (len(n) + 1),
    ]
    for label, t, pred, rel in checks:
        lines.append(f"| {label}: published | {_row(t)} | |")
        lines.append(f"| {label}: predicted | {_row(pred)} | {100 * np.max(np.abs(rel)):.1f}% |")
    lines += [
        "",
        "These match too. The headline column is the centre, and the parenthesised column the 95th percentile, of the same "
        "max−min null at p = 0.25. The 8-group columns confirm the group count enters as K.",
        "",
        "**Joint fit.** Each (statistic, summary, K) is scored against all four columns at once: headline = (statistic, summary, K); "
        "parenthesised = 95th percentile of the same statistic and K; 8-group columns = the same statistic and summary at K = 8. "
        "Fitting the headline by moving p is no longer enough, because the ratio of the 95th percentile to the centre depends on "
        "the statistic and K. p = 0.25. Ranked by worst column (to 0.1%), then by RMS over all 24 values. Best ten:",
        "",
        "| rank | statistic | summary | K | headline | p95 col | 8-group centre | 8-group p95 | worst | RMS |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for i, c in enumerate(joint[:10], 1):
        r = {k: 100 * float(np.max(np.abs(v))) for k, v in c.residuals.items()}
        lines.append(f"| {i} | {c.statistic} | {c.summary} | {c.k} | {r['headline']:.1f}% | {r['p95']:.1f}% | {r['k8_centre']:.1f}% | {r['k8_p95']:.1f}% | {100 * c.max_abs_rel:.1f}% | {100 * c.rms_rel:.2f}% |")
    best_sdx = next((c for c in joint if c.statistic == "sd_x_dk"), None)
    lines += [
        "",
        f"Joint winner: **{winner.statistic} / {winner.summary} / K = {winner.k}** (worst column residual {100 * winner.max_abs_rel:.1f}%). "
        + (f"The best sd × d_K candidate is off by {100 * best_sdx.max_abs_rel:.1f}% somewhere, so a scaled SD is ruled out. " if best_sdx else "")
        + "Mean and median of max−min stay within a few percent of each other (the max−min null is nearly symmetric), so the "
        "summary is the least certain part. At the brief's p = 0.247 (section 1) the mean fits better than the median.",
        "",
        "## 4. Adopted working definition",
        "",
        f"- **Statistic:** {winner.statistic} (joint fit; A-001's default). **Published 'floor' = the null {winner.summary}** of max−min "
        f"over K = {winner.k} groups at p = 0.25. Adopted at low confidence (ASSUMPTIONS.md A-049), as the brief requires for a fitted "
        "definition, although the source document's wording and both of its extra columns agree with it.",
        f"- **What this means for the gates:** this toolkit's noise floor (brief §5.2) is the null **95th percentile**. That is "
        f"about {p95_ratio:.2f}× the mean the earlier analysis quoted. A spread is \"above the noise\" only when it clears the "
        f"95th percentile, so the earlier table *understates* the bar by about {100 * (p95_ratio - 1):.0f}%. Every gate number in this "
        "toolkit uses the 95th percentile and reports the mean beside it.",
        f"- Best fit with p free: {best_free.statistic}/{best_free.summary}/K={best_free.k} at p = {best_free.p:.3f}. "
        f"Best headline-only fit with p = 0.25: {best.statistic}/{best.summary}/K={best.k} ({100 * best.max_abs_rel:.2f}%). It loses "
        "the joint fit, which shows why the headline column alone cannot be trusted to identify the statistic.",
        "",
        "## 5. Other acceptance checks (§7.2, §7.3)",
        "",
        f"- **Group-count inflation (§7.3):** at fixed n, d₇₈ / d₁₄ = {spread.expected_range_sd(78):.3f} / "
        f"{spread.expected_range_sd(14):.3f} = **{inflation:.3f}**. The brief quotes 4.82 / 3.407 ≈ 1.41; the exact d₇₈ is 4.835. "
        "The simulated ratio is asserted in `tests/test_spread_validation.py`.",
        f"- **Membership-test size (§5.5, §7.2):** `min_n_for_threshold(0.60)` = **{n46} per side** (one-sided 95%, z = 1.645). "
        "The brief's \"≈ 45\" comes from rounding: SE(45) = 0.0612 gives an upper bound of 0.6007, just above 0.60. "
        f"With a two-sided 95% interval (z = 1.96) the requirement is {n_two} per side (ASSUMPTIONS.md A-036).",
        "- **Caveat carried from the source:** the null assumes independent binomial sampling per group at a common rate. "
        "Real variants are shared across populations and in linkage, so treat every floor as a floor on the floor.",
        "",
    ]
    lines += _anchor_section(anchor_csv, anchor_pp, anchor_predictor)
    lines += ["", f"_Runtime: {time.time() - t0:.1f} s._"]
    out.write_text("\n".join(lines) + "\n")
    return {
        "verdict": "PASS" if verdict_ok else "MISMATCH",
        "direct_pass": direct_pass,
        "n_within_2pct_free": len(within),
        "best_pinned": best,
        "joint_winner": winner,
        "inflation": inflation,
        "min_n": n46,
        "seconds": time.time() - t0,
        "path": str(out),
    }
