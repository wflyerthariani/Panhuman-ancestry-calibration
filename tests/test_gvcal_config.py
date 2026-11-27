"""Config loading: defaults, the documented default.yaml, validation, paths."""

from pathlib import Path

import pytest

from gvcal import config

ROOT = Path(__file__).resolve().parents[1]


def test_default_yaml_matches_dataclass_defaults():
    """config/default.yaml documents every knob; it must say exactly what the code does."""
    from_file = config.load(ROOT / "config" / "default.yaml")
    built_in = config.load(None)
    a, b = from_file.to_dict(), built_in.to_dict()
    a.pop("out_dir"), b.pop("out_dir")  # resolved against different directories
    assert a == b
    assert not from_file.warnings


def test_example_local_parses():
    cfg = config.load(ROOT / "config" / "example-local.yaml")
    assert cfg.panel.columns.get("population") == "hgdp_tgp_meta.Population"
    assert "{chrom}" in cfg.callset.bcf


def test_unknown_key_warns(tmp_path):
    y = tmp_path / "c.yaml"
    y.write_text("spread:\n  iteratons: 5\n")
    cfg = config.load(y)
    assert any("iteratons" in w for w in cfg.warnings)


def test_relative_paths_resolve_against_config_dir(tmp_path):
    (tmp_path / "sub").mkdir()
    y = tmp_path / "sub" / "c.yaml"
    y.write_text("panel:\n  path: panel.tsv\ncallset:\n  bcf: 'calls.{chrom}.bcf'\n")
    cfg = config.load(y)
    assert cfg.panel.path == str((tmp_path / "sub" / "panel.tsv").resolve())
    assert cfg.bcf_for("chr22") == str(tmp_path / "sub" / "calls.chr22.bcf")


def test_cli_out_is_relative_to_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cfg = config.load(None, {"out_dir": "results"})
    assert cfg.out_dir == str((tmp_path / "results").resolve())


@pytest.mark.parametrize(
    "text",
    [
        "spread:\n  primary_statistic: range\n",
        "census:\n  primary_bin: nope\n",
        "census:\n  af_bins:\n    - {name: a, lo: 0.5, hi: 0.1}\n  primary_bin: a\ngates:\n  gate_a_bin: a\n",
        "power:\n  t3_threshold: 0.4\n",
        "spread:\n  iterations: ten\n",
    ],
)
def test_invalid_configs_rejected(tmp_path, text):
    y = tmp_path / "c.yaml"
    y.write_text(text)
    with pytest.raises(config.ConfigError):
        config.load(y)


def test_label_overrides_merge_with_defaults(tmp_path):
    y = tmp_path / "c.yaml"
    y.write_text("labels:\n  - name: alphamissense\n    path: am.tsv.gz\n  - name: extra\n    kind: table\n    path: x.tsv\n")
    cfg = config.load(y)
    am = cfg.label("alphamissense")
    assert am.path.endswith("am.tsv.gz") and am.damaging_classes == ["likely_pathogenic"]
    assert cfg.label("extra").kind == "table" and cfg.label("clinvar") is not None
