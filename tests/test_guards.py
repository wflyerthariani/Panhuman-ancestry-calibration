"""§6.8 guards: the ClinVar training-path guard, the ephemeral-path guard, read-only inputs."""

import os
from pathlib import Path

import pandas as pd
import pytest

from gvcal import config, guards, report
from gvcal.provenance import Provenance

PATTERNS = ["corpus", "train", "adapt"]


@pytest.mark.parametrize("path", ["/data/corpus/x.csv", "/data/Training_set/x.csv", "/x/ADAPTATION/run/y.parquet", "/home/u/train", "rel/corpus_v2/out.md"])
def test_training_paths_refused(path):
    with pytest.raises(guards.ClinVarGuardError):
        guards.assert_not_training_path(path, PATTERNS)


@pytest.mark.parametrize("path", ["/home/ubuntu/gvcal_runs/x.csv", "/data/eval/clinvar_counts.csv"])
def test_other_paths_allowed(path):
    guards.assert_not_training_path(path, PATTERNS)


def test_symlink_cannot_hide_a_training_directory(tmp_path):
    real = tmp_path / "the_corpus"
    real.mkdir()
    link = tmp_path / "innocent"
    link.symlink_to(real)
    with pytest.raises(guards.ClinVarGuardError):
        guards.assert_not_training_path(link / "x.csv", PATTERNS)


def _cfg(tmp_path, out, **guard_kw):
    cfg = config.load(None, {"out_dir": str(out)})
    cfg.guards.allow_ephemeral_output = True
    for k, v in guard_kw.items():
        setattr(cfg.guards, k, v)
    return cfg


def test_clinvar_lineage_write_hard_fails_even_with_ephemeral_allowed(tmp_path):
    out = tmp_path / "eval_out"
    cfg = _cfg(tmp_path, out)
    bad = tmp_path / "corpus" / "x.csv"
    with pytest.raises(guards.ClinVarGuardError):
        guards.check_write(bad, cfg, {"clinvar"})
    guards.check_write(bad, cfg, {"alphamissense"})  # not ClinVar-derived: allowed


def test_write_table_refuses_clinvar_frame_into_training_dir(tmp_path):
    cfg = _cfg(tmp_path, tmp_path / "adapt_corpus_out")
    prov = Provenance(cfg, "census")
    with pytest.raises(guards.ClinVarGuardError):
        report.write_table(cfg, prov, pd.DataFrame({"a": [1]}), "t", "t", "d", lineage={"clinvar"})
    assert not (tmp_path / "adapt_corpus_out").exists()


def test_check_output_dir_refuses_training_like_out_when_clinvar_configured(tmp_path):
    cfg = _cfg(tmp_path, tmp_path / "train_out")
    cfg.label("clinvar").path = str(tmp_path / "clinvar.vcf.gz")
    with pytest.raises(guards.ClinVarGuardError):
        guards.check_output_dir(cfg)
    cfg.label("clinvar").path = None
    guards.check_output_dir(cfg)  # no ClinVar in the run: the out dir name is not policed


def test_ephemeral_refused_by_default_and_warned_when_allowed(capsys):
    prefixes = ["/scratch", "/mnt/nvme", "/tmp"]
    for p in ("/scratch/run", "/mnt/nvme/x", "/tmp/out"):
        with pytest.raises(guards.EphemeralPathError):
            guards.assert_not_ephemeral(p, prefixes)
    guards.assert_not_ephemeral("/scratchpad_is_not_scratch/x", prefixes)
    guards.assert_not_ephemeral("/home/u/out", prefixes)
    guards._WARNED.clear()
    guards.assert_not_ephemeral("/tmp/out", prefixes, allow=True)
    assert "ephemeral" in capsys.readouterr().err


def test_default_prefixes_cover_the_server_nvme():
    cfg = config.load(None)
    assert guards.ephemeral_prefix("/opt/dlami/nvme/gvcal", cfg.guards.ephemeral_prefixes) == "/opt/dlami/nvme"


def test_inputs_are_never_written(tmp_path):
    inp = tmp_path / "panel.tsv"
    inp.write_text("s\tpop\n")
    with pytest.raises(guards.InputMutationError):
        guards.assert_not_input(inp, [str(inp)])
    with pytest.raises(guards.InputMutationError):
        guards.assert_not_input(str(inp) + ".csi", [str(inp)])
    d = tmp_path / "zipdir"
    d.mkdir()
    with pytest.raises(guards.InputMutationError):
        guards.assert_not_input(d / "x", [str(d)])
    guards.assert_not_input(tmp_path / "out" / "panel.tsv", [str(inp)])
    with pytest.raises(guards.InputMutationError):
        guards.open_input(inp, "w")


def test_config_forces_clinvar_eval_only(tmp_path):
    y = tmp_path / "c.yaml"
    y.write_text("labels:\n  - name: clinvar\n    eval_only: false\n")
    cfg = config.load(y)
    assert cfg.label("clinvar").eval_only is True
    assert any("evaluation-only" in w for w in cfg.warnings)


def test_cli_exit_code_for_clinvar_guard(tmp_path):
    from click.testing import CliRunner

    from gvcal.cli import main

    y = tmp_path / "c.yaml"
    (tmp_path / "clinvar.vcf.gz").write_bytes(b"")
    y.write_text(f"out_dir: {tmp_path / 'my_training_corpus'}\nlabels:\n  - name: clinvar\n    path: clinvar.vcf.gz\nguards:\n  allow_ephemeral_output: true\n")
    r = CliRunner().invoke(main, ["spread", "--config", str(y)])
    assert r.exit_code == 3, r.output
    assert "REFUSED" in r.output
