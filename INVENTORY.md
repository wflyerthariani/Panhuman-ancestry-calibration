# Inventory: what was in the repository before `gvcal`

Written first, before any `gvcal` code (brief §0.1). It records what existed on `main` at
commit `59f3cc7`, what each piece computes, how it relates to the `gvcal` brief, and what was
kept, ported or deleted.

## Summary

The repository did **not** contain a draft of the brief's deliverable one (variant census and
spread statistics, §5.1–5.2). It contained a different, complete pipeline: **`ancal`**, the
*data-readiness package* for the AVI (AlphaGenome Atlas Aggregate Variant Impact)
ancestry-calibration audit. `ancal` has 12 staged steps (0–11), driven by Snakemake. Its scope:

- samples and populations;
- reference files;
- DMS assay inventory and harmonisation;
- population site counts;
- ClinVar eligibility;
- the deliverable index.

`ancal` computes **no spread, null-distribution, power or held-out statistics**. Nothing in it
contradicts the brief. It answers a different question for a different deliverable, and its
outputs are under review by the team (`docs/DECISIONS.md`, review items R-01…R-14).

**Decision:** `ancal` is kept, untouched, as its own package. `gvcal` is a new package beside
it (`src/gvcal/`), with the layout in brief §4. Deleting `ancal` would destroy reviewed work
the brief does not ask to replace (see ASSUMPTIONS.md A-063).

## What existed, and what happened to it

| Path | What it is | Matches the brief? | Outcome |
|---|---|---|---|
| `src/ancal/` (25 modules, ~5,900 lines) | AVI data-readiness pipeline, stages 0–11 | No: different deliverable | **Kept unchanged** |
| `src/ancal/provenance.py` | Download manifest: URL, ETag, SHA-256, code commit | Partly (§2.6) | **Idea ported**: `gvcal/provenance.py` reuses the git-commit and SHA-256 helpers in simplified form, but records local inputs (size, mtime, checksum) rather than downloads |
| `src/ancal/stages/samples.py` | Resolves 4,094 post-QC samples in 80 populations from gnomAD metadata | Related to `gvcal panel` | **Not ported.** `gvcal panel` uses the brief's generic resolver. The finding is kept (see below) |
| `src/ancal/stages/population_variants.py` | Per-population AC/AN from genotypes with `bcftools +fill-tags -S` in one pass | Related to `gvcal census` | **Approach ported**: `gvcal census` uses the same single-pass `+fill-tags -S` grouping (ASSUMPTIONS.md A-066) |
| `src/ancal/sources/remote_vcf.py`, `hail_table.py`, `mavedb.py`, `uniprot.py` | Remote readers (HTTP range, Hail Table, APIs) | No: the brief forbids runtime network access | Kept for `ancal`; nothing ported |
| `config/analysis.yaml`, `data_sources.yaml`, `population_groups.yaml`, `dms_curation.tsv` | `ancal` configuration | No | Kept. `gvcal` has its own `config/default.yaml` |
| `workflow/Snakefile`, `Makefile` | `ancal` stage runner | No | Kept. `gvcal` uses its own CLI (`gvcal …`) |
| `tests/test_*.py` (9 files) | `ancal` unit tests | They test `ancal` behaviour, which the brief does not contradict | **All kept.** None deleted |
| `tables/`, `reports/`, `deliverables/` | `ancal` smoke-scope outputs (tracked) | No | Kept |
| `data_store/` | `ancal` smoke data (git-ignored, about 51 MB) | No | Kept, not tracked |
| `docs/DECISIONS.md` | `ancal` decision log (D-001…D-061 by the merge) | n/a | Kept. One pointer entry added (D-062) linking to the `gvcal` files |
| `README.md` | `ancal` README | n/a | **Rewritten**: opens with the five `gvcal` commands (brief §10). The `ancal` material moved to `docs/ANCAL_README.md` |
| `pyproject.toml` | `ancal` package only, Python ≥ 3.11, unpinned | Conflicts (§2.8: Python 3.12, pinned dependencies) | **Rewritten**: installs both packages. `gvcal`'s dependencies are pinned; `ancal`'s extra dependencies are an optional extra (A-064) |
| `environment.yml` | `ancal` conda env (Python 3.11) | n/a | Kept for `ancal`. Added `environment-gvcal.yml` (Python 3.12) |

## Findings in `ancal` that `gvcal` relies on

These came from the `ancal` work and from the team's own configs on the data server. They
shape `gvcal`'s defaults:

1. **78 versus 80 populations is a labelling difference, not missing data** (`ancal` D-014).
   gnomAD's `hgdp_tgp_meta.Population` column has 78 labels: it merges NorthernHan into Han,
   and PapuanHighlands and PapuanSepik into Papuan. The newer `population` column has 80. The
   team's corpus config (`gv-foundation-model/configs/corpus/adaptation_v0.yaml`) uses
   `hgdp_tgp_meta.Population`, so 78 is "the team's" count. `gvcal panel` reports both
   (A-003).
2. **The region column.** In the server's metadata file, `region` is empty (`NA`) for 3,229 of
   the 4,150 samples (every 1000 Genomes sample). The usable seven-region label is
   `hgdp_tgp_meta.Genetic.region` (`ancal` D-014).
3. **Relatedness.** `ancal` found 694 related and 3,400 unrelated among 4,094 post-QC samples,
   using Koenig et al.'s related-sample list. `gvcal kinship` computes its own KING-robust
   estimate instead, as the brief requires, so the two can be compared.

## What `gvcal` adds (new, brief §4)

`src/gvcal/` (CLI, config, provenance, guards, I/O, census, spread, power, kinship, gates,
report), `tests/test_spread_validation.py`, `test_power.py`, `test_columns.py`,
`test_guards.py`, `test_gvcal_*.py` plus `tests/fixtures/`, `config/default.yaml`,
`config/example-local.yaml`, `scripts/run_full.sh`, `ASSUMPTIONS.md`, `VALIDATION.md`.

The `ancal` and `gvcal` tests share `tests/`. `gvcal` tests are named `test_gvcal_*.py`, or are
the four files the brief names.
