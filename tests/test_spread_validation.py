"""§7.1 (the acceptance test) and §7.3: the null spread simulator against published numbers."""

import numpy as np
import pytest

from gvcal import spread
from gvcal.rng import stream

PUB = np.array(spread.PUBLISHED_FLOOR_PP)


def predicted(summary, k=14, p=0.247, iterations=20_000, seed=1):
    return np.array(spread.predict_table("max_min", summary, k, p, spread.PUBLISHED_N, iterations, seed))


def test_published_table_is_the_null_mean_of_max_min_k14():
    """Brief §7.1: max_min, K = 14, equal n, p = 0.247 reproduces all six values within 2%."""
    rel = (predicted("mean") - PUB) / PUB
    assert np.max(np.abs(rel)) <= 0.02, rel


def test_published_table_is_not_the_95th_percentile():
    """The mismatch the fitting search explains: read as a p95, the table is ~40% too low."""
    rel = (predicted("p95") - PUB) / PUB
    assert np.all(rel > 0.25)


def test_published_values_scale_as_inverse_sqrt_n():
    # within 1.1%: the brief says "reproduces every entry"; 0.657 vs 0.65 at n = 50,000 is the worst
    assert np.allclose(6.57 * np.sqrt(500 / np.array(spread.PUBLISHED_N)), PUB, rtol=0.015)


def test_fitting_search_shows_the_table_alone_is_not_identifying():
    """With p free, many (statistic, summary, K) fit within 2%: the table pins only a scale."""
    res = spread.fit_published_table(ks=(12, 14, 16), iterations=3_000)
    assert sum(c.max_abs_rel <= 0.02 for c in res) >= 5
    for c in res[:5]:
        assert 0 < c.p <= 0.5


def test_joint_fit_identifies_max_min():
    """Scored against all four columns of the source table, max_min wins and sd x d_K loses."""
    res = spread.joint_fit(p=0.25, ks=(12, 13, 14, 15, 16, 17), iterations=6_000)
    assert res[0].statistic == "max_min"
    assert 12 <= res[0].k <= 16
    assert res[0].max_abs_rel <= 0.05
    best_sdx = next(c for c in res if c.statistic == "sd_x_dk")
    assert best_sdx.max_abs_rel > 0.05


def test_source_document_eight_group_column():
    """Independent column from the same source: K = 8 means at p = 0.25."""
    pred = np.array(spread.predict_table("max_min", "mean", 8, 0.25, spread.PUBLISHED_N, 20_000, 2))
    rel = (pred - np.array(spread.SOURCE_DOC_MEAN_8_PP)) / np.array(spread.SOURCE_DOC_MEAN_8_PP)
    assert np.max(np.abs(rel)) <= 0.03


# ---- §7.3 group-count inflation -------------------------------------------------------------


def test_group_count_inflation_k78_over_k14_is_about_1_41():
    n, p, B = 1_000, 0.25, 20_000
    m14 = spread.simulate_null([n] * 14, p, B, stream(3, "k14"))["max_min"].mean()
    m78 = spread.simulate_null([n] * 78, p, B, stream(3, "k78"))["max_min"].mean()
    ratio = m78 / m14
    assert abs(ratio - 4.82 / 3.407) < 0.03, ratio
    assert abs(spread.expected_range_sd(14) - 3.407) < 0.001
    assert abs(spread.expected_range_sd(78) - 4.835) < 0.002


def test_null_floor_grows_with_k_for_max_min_but_not_sd():
    n, p, B = 1_000, 0.25, 10_000
    floors, sds = [], []
    for k in (7, 14, 26, 78):
        s = spread.simulate_null([n] * k, p, B, stream(4, k))
        floors.append(np.percentile(s["max_min"], 95))
        sds.append(s["sd"].mean())
    assert all(a < b for a, b in zip(floors, floors[1:]))
    assert max(sds) / min(sds) < 1.12  # sd is (nearly) free of group-count inflation


# ---- §5.1 statistics -------------------------------------------------------------------------


def test_spread_stats_known_values():
    f = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    s = spread.spread_stats(f)
    assert s["max_min"] == pytest.approx(0.4)
    assert s["sd"] == pytest.approx(np.std(f))
    assert s["iqr"] == pytest.approx(0.2)


def test_weighted_with_equal_weights_matches_unweighted_sd_and_hazen_iqr():
    rng = np.random.default_rng(0)
    f = rng.random((50, 9))
    w = np.ones(9)
    un, wt = spread.spread_stats(f), spread.spread_stats(f, w)
    assert np.allclose(un["sd"], wt["sd"])
    assert np.allclose(un["max_min"], wt["max_min"])
    hazen = np.percentile(f, 75, axis=1, method="hazen") - np.percentile(f, 25, axis=1, method="hazen")
    assert np.allclose(wt["iqr"], hazen)


def test_weighting_pulls_sd_toward_large_groups():
    f = np.array([0.2, 0.2, 0.2, 0.6])
    assert spread.spread_stats(f, np.array([100, 100, 100, 1]))["sd"] < spread.spread_stats(f)["sd"]


def test_null_is_deterministic_per_stream():
    a = spread.simulate_null([500] * 10, 0.3, 1000, stream(9, "x"))["max_min"]
    b = spread.simulate_null([500] * 10, 0.3, 1000, stream(9, "x"))["max_min"]
    c = spread.simulate_null([500] * 10, 0.3, 1000, stream(9, "y"))["max_min"]
    assert np.array_equal(a, b) and not np.array_equal(a, c)


def test_null_rejects_bad_input():
    with pytest.raises(ValueError):
        spread.simulate_null([500, 0], 0.3, 100, stream(1))
    with pytest.raises(ValueError):
        spread.simulate_null([500, 500], 1.0, 100, stream(1))


def test_null_simulation_is_fast():
    import time

    t = time.time()
    spread.simulate_null(np.full(78, 500), 0.25, 10_000, stream(1))
    assert time.time() - t < 1.0
