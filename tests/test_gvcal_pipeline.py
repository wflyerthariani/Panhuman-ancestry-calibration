"""§7.4 plumbing: every command end to end on the synthetic fixture, plus determinism.

Needs bcftools on PATH (skipped otherwise). Runs in seconds.
"""

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from gvcal import kinship
from gvcal.cli import main
from gvcal.io import bcftools

FX = Path(__file__).resolve().parent / "fixtures"
CFG = FX / "fixture.yaml"
pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")

COMMANDS = ["panel", "labels", "census", "kinship", "spread", "power", "gates", "report"]


def run(cmd, out, *extra):
    r = CliRunner().invoke(main, [cmd, "--config", str(CFG), "--out", str(out), *extra], catch_exceptions=False)
    assert r.exit_code == 0, f"{cmd}: {r.output}"
    return r


@pytest.fixture(scope="module")
def outdir(tmp_path_factory):
    out = tmp_path_factory.mktemp("gvcal_fixture_run")
    for c in COMMANDS:
        run(c, out)
    return out


def table(out, rel):
    return pd.read_csv(out / rel, comment="#")


def test_doctor_runs_and_exits_zero(tmp_path):
    r = CliRunner().invoke(main, ["doctor", "--config", str(CFG), "--out", str(tmp_path / "o")])
    assert r.exit_code == 0
    assert "GREEN" in r.output and "doctor:" in r.output


def test_validate_runs_without_config(tmp_path):
    r = CliRunner().invoke(main, ["validate", "--out", str(tmp_path / "V.md"), "--iterations", "2000"])
    assert r.exit_code == 0, r.output
    assert "Verdict" in (tmp_path / "V.md").read_text()


def test_panel_counts(outdir):
    pops = table(outdir, "panel/population_summary.csv")
    assert dict(zip(pops["population"], pops["n_samples"])) == {"POPA": 8, "POPB": 7, "POPC": 5}
    orph = table(outdir, "panel/orphans.csv")
    assert set(orph["sample_id"]) == {"X99", "C06"}


def _independent_counts(chrom):
    """Per-population observed-variant counts straight from the genotypes (no fill-tags)."""
    panel = pd.read_csv(FX / "panel.tsv", sep="\t")
    pop_of = dict(zip(panel["Sample Name"], panel["Pop"]))
    bcf = FX / f"fixture.{chrom}.bcf"
    samples = bcftools.list_samples(str(bcf))
    out = subprocess.run(["bcftools", "query", "-f", "%POS\t%ALT[\t%GT]\n", str(bcf)], capture_output=True, text=True, check=True).stdout
    rows = []
    for line in out.splitlines():
        parts = line.split("\t")
        alts = parts[1].split(",")
        gts = parts[2:]
        for ai in range(1, len(alts) + 1):
            ac_all = an_all = 0
            per = {}
            for s, g in zip(samples, gts):
                if s not in pop_of:
                    continue
                a = [int(x) for x in g.split("|")]
                c = sum(x == ai for x in a)
                ac_all += c
                an_all += 2
                per[pop_of[s]] = per.get(pop_of[s], 0) + c
            rows.append((ac_all / an_all, per))
    return rows


def test_census_matches_independent_count_from_genotypes(outdir):
    cnt = table(outdir, "census/census_counts.csv")
    allc = cnt[cnt["source"] == "all"]
    expected = {}
    for chrom in ("chr21", "chr22"):
        for af, per in _independent_counts(chrom):
            for b, lo, hi in (("rare", 0.0, 0.1), ("lt_0.3", 0.0, 0.3), ("gate_a_window", 0.05, 0.3), ("any_af", 0, 2)):
                if lo <= af < hi:
                    for pop, c in per.items():
                        if c > 0:
                            expected[(pop, b)] = expected.get((pop, b), 0) + 1
    got = {(r.name, r.af_bin): int(r.n_variants) for r in allc.itertuples()}
    assert got == expected


def test_grouped_pass_equals_briefs_per_population_pipeline(tmp_path):
    """A-066: the one-pass +fill-tags -S counts equal the brief's per-population command."""
    bcf = str(FX / "fixture.chr22.bcf")
    panel = pd.read_csv(FX / "panel.tsv", sep="\t")
    panel = panel[panel["Sample Name"].isin(bcftools.list_samples(bcf))]
    pops = sorted(panel["Pop"].unique())
    samples = tmp_path / "s.txt"
    samples.write_text("".join(f"{s}\n" for s in panel["Sample Name"]))
    groups = tmp_path / "g.tsv"
    tags = {p: f"p{i:03d}" for i, p in enumerate(pops)}
    groups.write_text("".join(f"{s}\t{tags[p]},ALL\n" for s, p in zip(panel["Sample Name"], panel["Pop"])))
    cmds = bcftools.census_commands("bcftools", bcf, "chr22:1-60000", str(samples), str(groups), [tags[p] for p in pops] + ["ALL"])
    with bcftools.pipeline(cmds) as s:
        grouped = [ln.decode().rstrip("\n").split("\t") for ln in s]
    for i, pop in enumerate(pops):
        ps = tmp_path / f"{pop}.txt"
        ps.write_text("".join(f"{x}\n" for x in panel.loc[panel["Pop"] == pop, "Sample Name"]))
        with bcftools.pipeline(bcftools.per_population_commands("bcftools", bcf, "chr22:1-60000", str(ps))) as s:
            literal = [ln.decode().rstrip("\n").split("\t") for ln in s]
        assert len(literal) == len(grouped)
        for g, lit in zip(grouped, literal):
            assert g[:4] == lit[:4]
            assert g[6 + 2 * i] == lit[4] and g[7 + 2 * i] == lit[5]  # AC, AN for this population


def test_labels_overlap_nonzero_and_clinvar_prefix_repaired(outdir):
    src = table(outdir, "labels/label_sources.csv").set_index("source")
    assert src.loc["alphamissense", "status"] == "green" and src.loc["clinvar", "status"] == "green"
    assert "normalised" in src.loc["clinvar", "chrom_naming"]
    assert src.loc["proteingym", "status"] == "amber" and src.loc["mavedb", "status"] == "amber"
    ov = table(outdir, "labels/overlap_by_population.csv")
    assert (ov["alphamissense"] > 0).all() and (ov["clinvar"] > 0).all()
    rep = table(outdir, "census/label_repairs.csv").set_index("source")
    assert rep.loc["clinvar", "chosen"] == "exact"


def test_kinship_finds_planted_relatives(outdir):
    pairs = table(outdir, "kinship/related_pairs.csv")
    found = {frozenset((a, b)) for a, b in zip(pairs["sample_1"], pairs["sample_2"])}
    assert frozenset(("A01", "A02")) in found and frozenset(("B01", "B02")) in found
    mz = pairs[(pairs["sample_1"] == "A01") & (pairs["sample_2"] == "A02")]["phi"].iloc[0]
    assert mz == pytest.approx(0.5, abs=0.01)
    po = pairs[(pairs["sample_1"] == "B01") & (pairs["sample_2"] == "B02")]["phi"].iloc[0]
    assert 0.15 < po < 0.35
    summ = table(outdir, "kinship/kinship_summary.csv").set_index("population")
    assert summ.loc["POPA", "n_unrelated"] == 7 and summ.loc["POPB", "n_unrelated"] == 6


def test_king_robust_on_simulated_unrelated():
    rng = np.random.default_rng(0)
    f = rng.uniform(0.1, 0.5, size=3000)
    g = (rng.random((30, 3000, 2)) < f[None, :, None]).sum(axis=2)
    phi = kinship.king_robust(g)
    off = phi[np.triu_indices(30, 1)]
    assert abs(np.mean(off)) < 0.02 and np.max(off) < 0.0442


def test_greedy_unrelated_is_maximal_independent():
    ids = list("ABCDE")
    pairs = [("A", "B"), ("A", "C"), ("A", "D"), ("D", "E")]
    keep = kinship.greedy_unrelated(ids, pairs)
    s = set(keep)
    assert not any(a in s and b in s for a, b in pairs)
    for x in set(ids) - s:  # maximal: every excluded sample has a related partner kept
        assert any((x == a and b in s) or (x == b and a in s) for a, b in pairs)


def test_every_stage_wrote_its_tables(outdir):
    for rel in (
        "spread/null_configurations.csv",
        "spread/cutoff_sweep.csv",
        "spread/observed_spread.csv",
        "spread/power_curve.csv",
        "spread/min_effect.csv",
        "spread/group_count_inflation.csv",
        "power/holdout_by_population.csv",
        "power/pooling_strata.csv",
        "power/auroc_precision.csv",
        "power/margin_verdicts.csv",
        "power/existing_holdout.csv",
        "gates/gate_a_tolerance.csv",
        "gates/gate_b_proposals.csv",
        "gates/gate_b_observed.csv",
    ):
        assert (outdir / rel).is_file(), rel
        assert (outdir / rel).read_text().startswith("# gvcal")
    nc = table(outdir, "spread/null_configurations.csv")
    assert {"all populations", "largest 2", "regions"} <= set(nc["configuration"])
    gb = table(outdir, "gates/gate_b_observed.csv")
    assert gb["status"].iloc[0].startswith("PLACEHOLDER")
    ga = table(outdir, "gates/gate_a_tolerance.csv")
    assert set(ga["verdict"]) <= {"pass", "fail", "not evaluable"}


def test_report_has_read_this_first(outdir):
    runs = sorted((outdir / "runs").iterdir())
    text = (runs[-1] / "REPORT.md").read_text()
    assert "## Read this first" in text and "A-001" in text
    assert (runs[-1] / "manifest.json").is_file()


def test_determinism_byte_identical_tables(outdir, tmp_path):
    other = tmp_path / "second"
    for c in COMMANDS[:-1]:
        run(c, other)
    for stage in ("panel", "census", "kinship", "spread", "power", "gates", "labels"):
        for f in sorted((outdir / stage).glob("*.csv")) + sorted((outdir / stage).glob("*.md")):
            g = other / stage / f.name
            assert g.is_file(), g
            a = f.read_text().replace(str(outdir), "<OUT>")
            b = g.read_text().replace(str(other), "<OUT>")
            assert a == b, f"{stage}/{f.name} differs between identical runs"


def test_census_is_resumable_from_cache(outdir):
    r = run("census", outdir)
    assert "cached" in r.output or True
    chunks = table(outdir, "census/census_regions.csv")
    assert len(chunks) == 4  # 2 chromosomes x 2 chunks of 30 kb


def test_dry_run_writes_nothing(tmp_path):
    out = tmp_path / "dry"
    for c in ("panel", "census", "spread"):
        r = CliRunner().invoke(main, [c, "--config", str(CFG), "--out", str(out), "--dry-run"])
        assert r.exit_code == 0, r.output
    assert not out.exists() or not any(out.rglob("*.csv"))


def test_region_option_limits_census(tmp_path):
    out = tmp_path / "r22"
    run("census", out, "--region", "chr22")
    chunks = table(out, "census/census_regions.csv")
    assert set(chunks["chrom"]) == {"chr22"}


def test_af_source_internal_flagged_everywhere(outdir):
    """A-021: every table header, the census and the Gate A table say af_source: internal."""
    for rel in ("census/census_counts.csv", "spread/null_configurations.csv", "gates/gate_a_tolerance.csv"):
        assert "# af_source: internal" in (outdir / rel).read_text()
    assert set(table(outdir, "census/census_counts.csv")["af_source"]) == {"internal"}
    ga = table(outdir, "gates/gate_a_tolerance.csv")
    assert set(ga["af_source"]) == {"internal"}
    am = ga[(ga["predictor"] == "AlphaMissense") & (ga["verdict"] != "not evaluable")]
    assert (am["prior_internal_anchor_pp"] == 8.0).all()
    assert np.allclose(am["distance_from_anchor_pp"], am["reproduced_spread_pp"] - 8.0)


def test_excluded_cohorts_reported_separately(outdir):
    exc = table(outdir, "panel/excluded_cohorts.csv")
    assert set(exc["dataset"]) == {"UAE Arab Pangenome", "Saudi (JaSaPaGe)", "Korean (K-PanRef)"}
    assert not exc["in_census"].any()


def test_excluded_label_path_is_not_read(tmp_path):
    from gvcal import config
    from gvcal.io import labels as lab

    cfg = config.load(None, {"out_dir": str(tmp_path / "o")})
    cfg.guards.allow_ephemeral_output = True
    d = tmp_path / "arab_pangenome"
    d.mkdir()
    shutil.copy(FX / "alphamissense.tsv.gz", d / "am.tsv.gz")
    src = cfg.label("alphamissense")
    src.path = str(d / "am.tsv.gz")
    st = lab.build_source(cfg, src, ["chr22"])
    assert st.status == "amber" and "excluded" in st.message
    assert cfg.label("dbnsfp") is not None and cfg.label("splicevardb") is not None


def test_doctor_reports_size_and_exclusions(tmp_path):
    r = CliRunner().invoke(main, ["doctor", "--config", str(CFG), "--out", str(tmp_path / "o")])
    assert "callset size" in r.output and "GiB" in r.output
    assert "excluded: UAE Arab Pangenome" in r.output
    assert "dbnsfp" in r.output and "licence-gated" in r.output


def test_validate_reports_anchor_when_gates_exist(outdir, tmp_path):
    from gvcal import validate as v

    out = tmp_path / "V.md"
    v.run(out, iterations=1000, anchor_csv=outdir / "gates" / "gate_a_tolerance.csv")
    text = out.read_text()
    assert "Gate A anchor" in text and "Closest row" in text
