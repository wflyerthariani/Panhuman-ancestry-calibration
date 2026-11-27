"""Label readers: real-world file quirks."""

import shutil
from pathlib import Path

import numpy as np

from gvcal import config
from gvcal.io import labels as lab

FX = Path(__file__).resolve().parent / "fixtures"


def _cfg(tmp_path):
    cfg = config.load(None, {"out_dir": str(tmp_path / "out")})
    cfg.guards.allow_ephemeral_output = True
    cfg.callset.chromosomes = ["chr21", "chr22"]
    cfg.reference_fasta = str(FX / "ref.fa")
    return cfg


def test_gzipped_sources_without_extension(tmp_path):
    """The server's files are BGZF with no extension ('alphamissense', 'clinvar')."""
    cfg = _cfg(tmp_path)
    shutil.copy(FX / "alphamissense.tsv.gz", tmp_path / "alphamissense")
    shutil.copy(FX / "clinvar.vcf.gz", tmp_path / "clinvar")
    am = cfg.label("alphamissense")
    am.path = str(tmp_path / "alphamissense")
    cv = cfg.label("clinvar")
    cv.path = str(tmp_path / "clinvar")
    for src in (am, cv):
        st = lab.build_source(cfg, src, cfg.callset.chromosomes)
        assert st.status == "green", st.message
        assert st.rows_kept > 0
        assert "100.0%" in st.ref_check


def test_variant_keys_are_stable():
    k1 = lab.variant_keys([100, 200], ["A", "C"], ["G", "T"])
    k2 = lab.variant_keys(np.array([100, 200]), np.array(["A", "C"], dtype=object), ["G", "T"])
    assert np.array_equal(k1, k2)
    assert k1[0] != lab.variant_keys([100], ["G"], ["A"])[0]


def test_normalize_chrom():
    assert [lab.normalize_chrom(c) for c in ("22", "chr22", "X", "chrx", "MT", "M")] == ["chr22", "chr22", "chrX", "chrX", "chrM", "chrM"]
