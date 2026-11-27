"""§3 column-alias resolver."""

import pytest

from gvcal.io import columns

SPEC = {"sample_id": ["sample_id", "sample", "s"], "population": ["population", "pop"], "region": ["region", "super_population"]}


def test_exact_alias():
    r = columns.resolve(["s", "population", "region"], SPEC)
    assert r.mapping == {"sample_id": "s", "population": "population", "region": "region"}
    assert r.how["sample_id"].startswith("alias")


def test_case_and_punctuation_insensitive():
    r = columns.resolve(["Sample", "POP", "Super Population"], SPEC)
    assert r.mapping == {"sample_id": "Sample", "population": "POP", "region": "Super Population"}
    assert "case-insensitive" in r.how["population"]
    assert "punctuation-insensitive" in r.how["region"]


def test_priority_follows_alias_order():
    r = columns.resolve(["s", "sample", "pop", "population", "region"], SPEC)
    assert r.mapping["sample_id"] == "sample" and r.mapping["population"] == "population"
    assert r.candidates["sample_id"] == ["sample", "s"]


def test_explicit_wins_and_is_never_replaced():
    r = columns.resolve(["s", "my_pop", "pop", "region"], SPEC, explicit={"population": "my_pop"})
    assert r.mapping["population"] == "my_pop" and r.how["population"] == "explicit (config)"
    with pytest.raises(columns.ColumnResolutionError) as e:
        columns.resolve(["s", "pop", "region"], SPEC, explicit={"population": "Population"})
    assert "never replaced by aliases" in str(e.value)


def test_error_prints_header_and_aliases():
    with pytest.raises(columns.ColumnResolutionError) as e:
        columns.resolve(["id_x", "grp", "where"], SPEC, source="panel.tsv")
    msg = str(e.value)
    assert "panel.tsv" in msg and "'id_x'" in msg and "'grp'" in msg
    assert "'sample_id'" in msg and "'pop'" in msg and "panel.columns" in msg


def test_optional_columns_may_be_missing():
    r = columns.resolve(["s", "pop"], SPEC, required={"sample_id", "population"})
    assert "region" not in r.mapping


def test_real_world_headers():
    gnomad = ["s", "project_meta.sample_id", "hgdp_tgp_meta.Population", "hgdp_tgp_meta.Genetic.region", "population", "region"]
    r = columns.resolve(gnomad, columns.PANEL_COLUMNS)
    assert r.mapping["sample_id"] == "s" and r.mapping["population"] == "population"
    assert "hgdp_tgp_meta.Genetic.region" in r.candidates["region"]
    thousand_g = ["sample", "pop", "super_pop", "gender"]
    r = columns.resolve(thousand_g, columns.PANEL_COLUMNS)
    assert r.mapping == {"sample_id": "sample", "population": "pop", "region": "super_pop"}
    am = ["#CHROM", "POS", "REF", "ALT", "genome", "uniprot_id", "transcript_id", "protein_variant", "am_pathogenicity", "am_class"]
    r = columns.resolve(am, columns.ALPHAMISSENSE_COLUMNS)
    assert r.mapping["chrom"] == "#CHROM" and r.mapping["score"] == "am_pathogenicity"
