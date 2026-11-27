"""§7.2 power functions, plus held-out sizing and the paired designs."""

import math

import numpy as np
import pytest

from gvcal import power, spread
from gvcal.rng import stream


# ---- Hanley–McNeil ------------------------------------------------------------------------------


def test_null_se_matches_hand_computation():
    # A = 0.5: SE(n) = sqrt((0.25 + (n - 1)/6) / n^2)
    for n, expected in ((10, math.sqrt((0.25 + 9 / 6) / 100)), (45, math.sqrt((0.25 + 44 / 6) / 2025)), (46, 0.0605192)):
        assert float(power.null_auc_se(n)) == pytest.approx(expected, rel=1e-5)
    assert float(power.null_auc_se(45)) == pytest.approx(0.0611952, rel=1e-5)


def test_hanley_mcneil_general_case_by_hand():
    a, n1, n2 = 0.8, 50, 80
    q1, q2 = a / (2 - a), 2 * a * a / (1 + a)
    se = math.sqrt((a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n2 - 1) * (q2 - a * a)) / (n1 * n2))
    assert float(power.hanley_mcneil_se(a, n1, n2)) == pytest.approx(se)
    assert math.isnan(float(power.hanley_mcneil_se(0.8, 0, 10)))


def test_min_n_for_threshold_060_is_about_45():
    n = power.min_n_for_threshold(0.60)
    assert 44 <= n <= 46
    assert n == 46  # exact: SE(45) gives 0.6007, just above the threshold
    assert 0.5 + 1.645 * float(power.null_auc_se(n)) < 0.60
    assert 0.5 + 1.645 * float(power.null_auc_se(n - 1)) >= 0.60


def test_two_sided_needs_more():
    assert power.min_n_for_threshold(0.60, two_sided=True) == 65


def test_se_decreases_in_n():
    se = power.null_auc_se(np.arange(2, 500))
    assert np.all(np.diff(se) < 0)


def test_required_n_grows_as_threshold_tightens():
    ns = [power.min_n_for_threshold(t) for t in (0.70, 0.65, 0.60, 0.55, 0.52)]
    assert all(a < b for a, b in zip(ns, ns[1:]))
    with pytest.raises(ValueError):
        power.min_n_for_threshold(0.5)


# ---- §5.3 power curve ------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def curve():
    n = [1000] * 14
    deltas = np.arange(0.25, 6.01, 0.25)
    return spread.power_curve(n, 0.25, 7.9, deltas, 0.8, 4000, lambda lbl: stream(11, "curve", lbl))


def test_power_curve_is_monotone(curve):
    assert np.all(np.diff(curve.power_paired) >= -0.02)  # up to Monte Carlo error
    assert curve.power_paired[-1] > curve.power_paired[0]


def test_power_curve_crosses_080_exactly_once(curve):
    above = curve.power_paired >= 0.80
    assert above.any() and not above.all()
    crossings = np.sum(above[1:] != above[:-1])
    assert crossings == 1
    assert curve.min_effect_pp == pytest.approx(curve.deltas_pp[np.argmax(above)])


def test_power_at_zero_effect_is_alpha():
    pc = spread.power_curve([800] * 10, 0.3, 6.0, [0.0], 0.8, 6000, lambda lbl: stream(12, lbl))
    assert pc.power_paired[0] == pytest.approx(0.05, abs=0.02)


def test_floor_criterion_is_stricter(curve):
    assert np.all(curve.power_floor <= curve.power_paired + 1e-9)


def test_paired_bootstrap_equals_explicit_variant_resampling():
    """Multinomial over joint-call cells == resampling variants within population (§5.3)."""
    rng = np.random.default_rng(5)
    k, n = 4, 300
    pop = np.repeat(np.arange(k), n)
    base = rng.random(k * n) < np.repeat([0.2, 0.3, 0.25, 0.35], n)
    adapt = np.where(rng.random(k * n) < 0.85, base, ~base)
    fast = spread.paired_bootstrap_spread_reduction(pop, base, adapt, k, 4000, stream(13))
    reds = []
    for _ in range(1500):
        idx = np.concatenate([rng.choice(np.nonzero(pop == i)[0], size=n, replace=True) for i in range(k)])
        fb = np.array([base[idx][pop[idx] == i].mean() for i in range(k)])
        fa = np.array([adapt[idx][pop[idx] == i].mean() for i in range(k)])
        reds.append((fb.max() - fb.min()) - (fa.max() - fa.min()))
    assert fast["bootstrap_se_pp"] == pytest.approx(np.std(reds) * 100, rel=0.12)


# ---- §5.4 AUROC ------------------------------------------------------------------------------------


def test_auroc_matches_brute_force():
    rng = np.random.default_rng(1)
    s = rng.normal(size=200)
    y = rng.random(200) < 0.4
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in s[y] for b in s[~y]])
    assert power.auroc(s, y) == pytest.approx(brute)


def test_weighted_auc_with_unit_weights_equals_auroc():
    rng = np.random.default_rng(2)
    s = np.round(rng.normal(size=150), 1)  # ties on purpose
    y = rng.random(150) < 0.5
    o = np.argsort(s, kind="stable")
    w = np.ones((1, 150))
    assert power._weighted_auc(s[o], y[o], w)[0] == pytest.approx(power.auroc(s, y))


def test_paired_delta_se_is_much_smaller_than_unpaired():
    sb, sa, y = power.simulate_binormal_scores(400, 600, 0.8, 0.9, stream(3, "sim"))
    assert power.auroc(sb, y) == pytest.approx(0.8, abs=0.04)
    bs = power.paired_bootstrap_auroc_delta(sb, sa, y, None, 600, stream(3, "boot"))
    unpaired = math.sqrt(2) * float(power.hanley_mcneil_se(0.8, 400, 600))
    assert bs["delta_se"] < 0.6 * unpaired


def test_margin_verdict_multiplier():
    v = power.margin_verdict(0.02, 0.005, 1000, 1000)
    assert v["multiplier"] == pytest.approx(1.95996 + 0.84162, rel=1e-4)
    assert v["resolvable"] is True and "is resolvable" in v["verdict"]
    assert power.margin_verdict(0.01, 0.005, 1000, 1000)["resolvable"] is False


# ---- §5.5 held-out sizing --------------------------------------------------------------------------


def test_repetition_factor_formula():
    rf = power.repetition_factor(385e6, 40, 2.875e9, 1024)
    assert rf == pytest.approx(385e6 / (40 * 2.875e9 / 1024))
    assert power.repetition_factor(385e6, 0, 2.875e9, 1024) == math.inf


def pops():
    return [
        power.Population("BIG", "AFR", 120, 100),
        power.Population("S1", "AFR", 10, 8),
        power.Population("S2", "AFR", 17, 15),
        power.Population("S3", "AFR", 80, 70),
        power.Population("T1", "OCE", 12, 6),
    ]


def test_holdout_table_fields_and_rules():
    rows = power.holdout_table(pops(), 46, 0.1, 5, "total", 385e6, 2.875e9, 1024, [8192])
    assert len(rows) == 5 * 4
    big = {r["rule"]: r for r in rows if r["population"] == "BIG"}
    assert big["power_based"]["t3_powered"] is True and big["power_based"]["n_holdout_recommended"] == 46
    assert big["power_based"]["n_train_remaining"] == 120 - 46
    s1 = {r["rule"]: r for r in rows if r["population"] == "S1"}
    assert s1["power_based"]["n_holdout_recommended"] == 0 and s1["fixed_count"]["n_holdout_recommended"] == 4
    for r in rows:
        assert {"n_total", "n_unrelated", "n_holdout_required", "t3_powered", "n_holdout_recommended", "n_train_remaining", "repetition_factor"} <= set(r)
        assert r["repetition_factor_ctx8192"] == pytest.approx(8 * r["repetition_factor"]) or math.isinf(r["repetition_factor"])


def test_pooling_strata_reach_requirement_where_possible():
    strata = power.pooling_strata(pops(), 46)
    afr = [s for s in strata if s["region"] == "AFR"]
    assert len(afr) == 1 and afr[0]["powered"] is True and afr[0]["n_unrelated"] == 93
    assert set(afr[0]["populations"].split(",")) == {"S1", "S2", "S3"}
    oce = [s for s in strata if s["region"] == "OCE"]
    assert oce[0]["powered"] is False
    alloc = dict(x.split(":") for x in afr[0]["holdout_per_population"].split(","))
    assert sum(int(v) for v in alloc.values()) == 46


def test_existing_holdout_assessment():
    rows = power.existing_holdout_assessment({"BIG": 50, "S1": 3, "GHOST": 2}, pops(), 0.60)
    by = {r["population"]: r for r in rows}
    assert by["BIG"]["n_per_side_testable"] == 50 and by["BIG"]["t3_can_pass"] is True
    assert by["S1"]["t3_can_pass"] is False
    assert by["GHOST"]["in_panel"] is False and by["S2"]["n_held_out"] == 0
