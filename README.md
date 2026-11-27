# gvcal: how much ancestry "spread" is just noise?

`gvcal` is a CPU-only toolkit that answers two questions for the model-evaluation gates. It
needs no GPU and no network access, and it never modifies its inputs.

1. **How big is the ancestry spread of a perfectly unbiased model?** That is the *null
   distribution*, or noise floor. It is computed from the real number of populations and the
   real per-population variant counts. Every gate threshold is set relative to it.
2. **How many people must be held out** so that the membership test (T3) can pass?

> **Read first:** [ASSUMPTIONS.md](ASSUMPTIONS.md) · [VALIDATION.md](VALIDATION.md) · [INVENTORY.md](INVENTORY.md)
>
> Every decision made without supervision is logged in ASSUMPTIONS.md. **Review the
> low-confidence entries before quoting any number externally.** VALIDATION.md shows that the
> toolkit reproduces the earlier published noise-floor table, and what that table actually
> measured. INVENTORY.md records what was already in this repository: the `ancal` AVI
> data-readiness pipeline, kept as it was. Its README is [docs/ANCAL_README.md](docs/ANCAL_README.md).

## The five commands that matter

```bash
gvcal validate                                           # ~10 s, no data needed
gvcal doctor --config config/local.yaml                  # ~2 s
gvcal census --config config/local.yaml --region chr22   # ~10 min: time this, then extrapolate
gvcal census --config config/local.yaml                  # ~3.5 h: run detached (nohup)
gvcal spread --config config/local.yaml && gvcal gates --config config/local.yaml
```

Runtimes measured on the 16-vCPU data server, 27 Nov 2026, with 8 workers:

- `doctor`: 1.5 s.
- First `labels` build: 2.2 min, 4.8 GB peak RAM. It reads 71M AlphaMissense rows once; later runs use the cache.
- chr22 census: 8.1 min.
- Genome-wide census: about 3.5 h, extrapolated from chr22 by file size (chr22 is 1/64 of the 337 GiB).

For the full set, run `gvcal kinship`, `gvcal power` and `gvcal report` after the census.
`scripts/run_full.sh config/local.yaml` runs everything in order: chr22 first, then
genome-wide. Every command takes `--config`, `--out`, `--seed`, `--verbose` and `--dry-run`.

## Setup (new server)

```bash
git clone <this repo> && cd <repo> && git checkout gvcal-toolkit
scripts/setup_env.sh          # Miniforge if needed, the gvcal env, tests, validate (~5 min)
$EDITOR config/local.yaml     # created from config/example-local.yaml: check every path
gvcal doctor --config config/local.yaml
```

Manual equivalent: `mamba env create -f environment-gvcal.yml && conda activate gvcal && pip
install -e . --no-deps && pytest -q`. The tests run in about 30 s on the synthetic fixture.

`config/default.yaml` documents every setting. The example config already points at the
team's data server layout.

## Words used below

- **Variant**: a position where some people's DNA differs from the reference genome.
  **Labelled** variants have a trusted "damaging or not" label from a predictor or database
  (AlphaMissense, ClinVar).
- **AF (allele frequency)**: the fraction of chromosomes in the panel carrying the variant.
  "Rare" means AF < 0.001 by default.
- **Spread**: across populations, max − min (or SD, or IQR) of the fraction of labelled
  variants called damaging, in percentage points (pp).
- **Null / noise floor**: the spread you would see with *no* ancestry effect, from sampling
  noise alone. The floor is the null's 95th percentile.
- **BCF**: the binary genotype file, read only through `bcftools`.
- **T3 / LiRA**: the membership-inference test. It passes when the upper 95% bound on its AUC
  is below 0.60.

## What each output table means

Outputs go to `<out_dir>/<stage>/` as CSV (with a provenance header) plus Markdown.
`gvcal report` assembles them into `<out_dir>/runs/<timestamp>/REPORT.md`, which opens with
"Read this first".

| Table | One sentence |
|---|---|
| `panel/population_summary` | People per population after reconciling with the BCF. The population count (78 or 80) is the headline. |
| `panel/alternative_labels` | How many populations each candidate label column gives. |
| `labels/label_sources` | Each label source: used, skipped or dropped, with rows kept and the reference check. |
| `labels/overlap_by_population` | Labelled variants observed in each population, per source; a zero here is a broken join. |
| `census/census_counts` | Per population × AF bin: all observed variants, plus labelled and damaging counts per source. |
| `kinship/kinship_summary` | Related pairs and the unrelated-set size per population, with (near-)empty sets flagged. |
| `spread/null_configurations` | **The noise floor** for all populations, the 26 largest, and the 7 regions. |
| `spread/cutoff_sweep` | The floor as small populations are dropped: where to draw "gate" versus "report only". |
| `spread/observed_spread` | The spread actually observed, beside its floor and a p-value. |
| `spread/group_count_inflation` | Why 78 groups inflate max−min about 1.42× over 14 at equal size, while SD does not. |
| `spread/power_curve`, `spread/min_effect` | Power to detect a spread reduction, and the smallest detectable one (item 3.3a). |
| `power/auroc_precision`, `power/margin_verdicts` | Whether an AUROC margin of 0.01 / 0.02 / 0.05 is resolvable, paired versus unpaired (3.3b). |
| `power/t3_requirement` | People needed per side for T3 at each threshold (46 at 0.60). |
| `power/holdout_by_population` | Held-out proposals per population and rule, with repetition factor and `t3_powered`. |
| `power/pooling_strata` | Under-powered populations pooled by region until T3 is powered. |
| `power/existing_holdout` | The held-out list already drawn for the corpus: can T3 pass? |
| `gates/gate_a_tolerance` | Gate A per published predictor: floor, tolerance, reproduced versus published, pass/fail. |
| `gates/gate_b_proposals` | Gate B: min_effect_pp and the margin guidance, with their inputs. |

## If a number looks wrong, check these three things

1. **Which statistic and which percentile?** `max_min` grows with the number of groups, `sd`
   does not. The *floor* is the 95th percentile; the earlier 14-group table quoted the *mean*,
   about 1.4× lower (VALIDATION.md). Mixing them is the commonest error.
2. **Did the label join work, and how big is n?** Open `labels/overlap_by_population` and
   `census/label_repairs`. A source that matches almost nothing, or needed a repair, makes every
   downstream number about a different variant set. Then check `n_min` in
   `spread/null_configurations`: small populations dominate a max−min floor.
3. **Which scope and which bin?** `census/census_regions` lists the chromosomes covered. A
   `--region chr22` run gives chr22-only counts, which are about 2% of the genome and make the
   floors much higher. The AF bin is the panel's own frequency (ASSUMPTIONS.md A-065), not
   gnomAD's.

## Hard rules the code enforces

- **ClinVar is evaluation-only.** Any write of ClinVar-derived data to a path containing
  `corpus`, `train` or `adapt` fails with exit code 3, always (`src/gvcal/guards.py`).
- **No durable output on scratch or NVMe.** `/scratch`, `/mnt/nvme`, `/tmp` and
  `/opt/dlami/nvme` are refused as output locations.
- **Inputs are read-only. Results are deterministic**: same config and inputs, byte-identical
  tables. Wall-clock times live in each stage's `manifest.json`.

## Repository layout

```text
src/gvcal/        spread.py, power.py, gates.py (pure statistics) · census.py, kinship.py ·
                  io/ (panel, bcftools, labels, columns, fasta) · guards.py · provenance.py ·
                  report.py · pipeline.py (stage runners) · cli.py · validate.py
config/           default.yaml (all knobs, documented) · example-local.yaml (copy this)
tests/            the §7 acceptance tests + fixtures/ (synthetic BCF, panel, labels)
scripts/          run_full.sh
src/ancal/ ...    the earlier AVI data-readiness pipeline (docs/ANCAL_README.md)
```
