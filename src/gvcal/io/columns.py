"""Column-name resolver for inputs whose headers vary by consortium (brief §3).

Order of precedence for each canonical column:

1. an explicit name from config: it must exist exactly as written, with no fallback;
2. the first alias that matches the header exactly;
3. the first alias that matches ignoring case;
4. the first alias that matches after removing everything except letters and digits.

When nothing matches a required column, ``ColumnResolutionError`` prints the actual header
and every alias tried. The resolver never guesses silently: ``Resolution.how`` records which
rule fired for each column, and callers log it.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterable, Mapping, Sequence


class ColumnResolutionError(ValueError):
    pass


def _norm(name: str) -> str:
    return re.sub(r"[^0-9a-z]", "", name.lower())


@dataclass
class Resolution:
    source: str
    mapping: dict[str, str] = field(default_factory=dict)  # canonical -> actual header name
    how: dict[str, str] = field(default_factory=dict)  # canonical -> rule that fired
    candidates: dict[str, list[str]] = field(default_factory=dict)  # canonical -> all matching columns

    def describe(self) -> str:
        return "; ".join(f"{k} <- {self.mapping[k]!r} ({self.how[k]})" for k in self.mapping)


def candidates_for(header: Sequence[str], aliases: Iterable[str]) -> list[str]:
    """Every header column matching any alias, in alias priority order, without duplicates."""
    out: list[str] = []
    hdr = list(header)
    for alias in aliases:
        for rule in (lambda h: h == alias, lambda h: h.lower() == alias.lower(), lambda h: _norm(h) == _norm(alias)):
            for h in hdr:
                if rule(h) and h not in out:
                    out.append(h)
    return out


def resolve(
    header: Sequence[str],
    spec: Mapping[str, Sequence[str]],
    explicit: Mapping[str, str] | None = None,
    required: Iterable[str] | None = None,
    source: str = "input",
) -> Resolution:
    """Map canonical column names to the header's actual names.

    ``spec`` maps canonical name -> alias list. ``required`` defaults to every key of ``spec``.
    """
    explicit = dict(explicit or {})
    header = [h.strip() for h in header]
    req = set(spec) if required is None else set(required)
    res = Resolution(source=source)
    problems = []
    for canon, aliases in spec.items():
        res.candidates[canon] = candidates_for(header, aliases)
        if canon in explicit and explicit[canon]:
            name = explicit[canon]
            if name in header:
                res.mapping[canon], res.how[canon] = name, "explicit (config)"
            else:
                problems.append(
                    f"  {canon}: config names column {name!r}, which is not in the header "
                    f"(explicit names are never replaced by aliases)"
                )
            continue
        found = None
        for rule, label in (
            (lambda h, a: h == a, "alias"),
            (lambda h, a: h.lower() == a.lower(), "alias, case-insensitive"),
            (lambda h, a: _norm(h) == _norm(a), "alias, punctuation-insensitive"),
        ):
            for alias in aliases:
                hits = [h for h in header if rule(h, alias)]
                if hits:
                    found = (hits[0], f"{label} {alias!r}")
                    break
            if found:
                break
        if found:
            res.mapping[canon], res.how[canon] = found
        elif canon in req:
            problems.append(f"  {canon}: none of the aliases matched: {', '.join(repr(a) for a in aliases)}")
    if problems:
        shown = ", ".join(repr(h) for h in header[:60]) + (" ..." if len(header) > 60 else "")
        raise ColumnResolutionError(
            f"{source}: cannot resolve column(s):\n" + "\n".join(problems) + f"\n  actual header ({len(header)} columns): {shown}\n"
            "  Fix: name the columns explicitly in the config (e.g. panel.columns: {population: <name>})."
        )
    return res


# Canonical names and aliases per input kind. Order is priority.
PANEL_COLUMNS: dict[str, list[str]] = {
    "sample_id": ["sample_id", "sample", "s", "iid", "id", "sample_name", "individual_id", "subject_id", "Sample"],
    "population": [
        "population",
        "pop",
        "hgdp_tgp_meta.Population",
        "original_population",
        "population_label",
        "population_code",
        "subpop",
    ],
    "region": [
        "region",
        "super_population",
        "superpopulation",
        "super_pop",
        "superpop",
        "hgdp_tgp_meta.Genetic.region",
        "genetic_region",
        "population_group",
        "continental_group",
        "continent",
    ],
}

ALPHAMISSENSE_COLUMNS: dict[str, list[str]] = {
    "chrom": ["#CHROM", "CHROM", "chrom", "chromosome", "chr"],
    "pos": ["POS", "pos", "position", "start"],
    "ref": ["REF", "ref", "ref_allele", "reference"],
    "alt": ["ALT", "alt", "alt_allele", "alternate"],
    "score": ["am_pathogenicity", "score", "pathogenicity"],
    "class": ["am_class", "class", "label", "prediction"],
    "uniprot_id": ["uniprot_id", "uniprot", "accession"],
    "protein_variant": ["protein_variant", "protein_change", "hgvs_p"],
}

TABLE_LABEL_COLUMNS: dict[str, list[str]] = {
    "chrom": ["chrom", "#CHROM", "CHROM", "chromosome", "chr", "seqname"],
    "pos": ["pos", "POS", "position", "start", "bp"],
    "ref": ["ref", "REF", "ref_allele", "reference"],
    "alt": ["alt", "ALT", "alt_allele", "alternate"],
    "score": ["score", "DMS_score", "value", "pathogenicity"],
    "class": ["class", "label", "DMS_score_bin", "clinical_significance", "clnsig"],
}

PROTEINGYM_COLUMNS: dict[str, list[str]] = {
    "mutant": ["mutant", "mutation", "variant"],
    "score": ["DMS_score", "score"],
    "class": ["DMS_score_bin", "score_bin", "class"],
}

UNIPROT_MAP_COLUMNS: dict[str, list[str]] = {
    "entry_name": ["entry_name", "Entry Name", "UniProt_ID", "uniprot_entry", "name"],
    "accession": ["accession", "Entry", "uniprot_accession", "uniprot_id"],
}

HOLDOUT_COLUMNS: dict[str, list[str]] = {
    "sample_id": ["id", "sample_id", "sample", "s", "iid"],
    "population": ["population", "pop", "hgdp_tgp_meta.Population"],
}

MODEL_SCORE_COLUMNS: dict[str, list[str]] = {
    "chrom": ["chrom", "#CHROM", "CHROM", "chromosome", "chr"],
    "pos": ["pos", "POS", "position"],
    "ref": ["ref", "REF"],
    "alt": ["alt", "ALT"],
    "score": ["score", "model_score", "llr", "delta_ll", "prediction"],
}
