# ASSUMPTIONS: every decision made without supervision

This file records every judgement call made while building and running `gvcal`, with no one
available to ask (brief §0.2). IDs are stable and never renumbered. Each entry names the config
knob that changes it.

**Low-confidence entries can each move a headline number. Review them before quoting any
number externally.** `gvcal report` copies every low-confidence ID into the "Read this first"
section of the run report. Decisions made at run time (label-join repairs, fallbacks) are
logged per run in `<out>/<stage>/decisions.json`; the run report lists them too.

## Summary

| ID | Decision | Confidence |
|---|---|---|
| A-001 | Primary spread statistic is max−min; sd and iqr are always reported too | low |
| A-002 | "Q9" and "B5" are not interpreted | medium |
| A-003 | Population label = `hgdp_tgp_meta.Population` (78 levels); the 80-level `population` column is reported beside it | medium |
| A-004 | Primary rare bin is AF < 0.001 on the panel's own AF, with sensitivity bins < 0.01 and < 0.0001 | medium |
| A-005 | Damaging = each source's own class label (AlphaMissense `likely_pathogenic`; "ambiguous" counts as not damaging) | low |
| A-006 | Pooled damaging rate p is measured from the data; 0.247 is the fallback | high |
| A-007 | 10,000 simulation iterations | high |
| A-008 | Related means KING kinship ≥ 0.0442 (third degree) | high |
| A-009 | Unrelated set = greedy maximal independent set (heuristic) | medium |
| A-010 | tokens_per_population = 385e6 | high |
| A-011 | context_length = 1024 per the brief, though the corpus uses 8,192; both are reported | low |
| A-012 | usable_genome_bases = 2.875e9 | medium |
| A-013 | T3 passes when the upper 95% bound on AUC is < 0.60 | medium |
| A-014 | Base AUROC 0.8 for precision reporting | medium |
| A-015 | Candidate accuracy margins 0.01, 0.02, 0.05 | high |
| A-016 | Gate A tolerance = max(2 × null floor95, 1.0 pp) | medium |
| A-017 | Power target 0.80 for min_effect_pp | high |
| A-018 | Chromosomes normalised to `chr`-prefixed names | high |
| A-019 | A missing or unusable label source is skipped and the run continues | high |
| A-020 | Model scores absent: the Gate B observed comparison is a labelled placeholder | high |
| A-021 | gnomAD v4.1 is not on disk: AF comes from our own callset, and every output is flagged `af_source: internal` | high |
| A-022 | Arab Pangenome, Saudi JaSaPaGe and Korean K-PanRef are excluded from the census and reported separately | high |
| A-023 | When the callset is on both EBS and `/scratch`, the EBS copy is read and the duplicate noted | high |
| A-024 | SpliceVarDB and dbNSFP are absent (licence-gated): skipped into amber, never fatal | high |
| A-025 | Autosomes only (chrX excluded) | medium |
| A-026 | Weighted max−min equals unweighted; weights apply to sd and iqr | medium |
| A-027 | Percentile methods: linear (unweighted), Hazen (weighted) | high |
| A-028 | "26 larger populations" = the 26 with most labelled variants | medium |
| A-029 | Gate A bin = AF 0.001–0.01, with a top-quartile damaging rule as a sensitivity row | medium |
| A-030 | min_effect criterion = 95th percentile of the paired reduction under Δ = 0 | low |
| A-031 | Alternative model: evenly spaced true rates, adapted rates shrunk toward p, call correlation 0.8 | low |
| A-032 | Base model's true spread = 7.9 pp (AlphaMissense's published value) | low |
| A-033 | ClinVar: missense only, any review status, P/LP vs B/LB | medium |
| A-034 | Paired ΔAUROC SE comes from simulated binormal scores until real scores exist | low |
| A-035 | A margin is resolvable when it is ≥ 2.80 × paired SE | medium |
| A-036 | T3 bound is one-sided (z = 1.645) as in the brief's formula; two-sided is reported | medium |
| A-037 | T3 needs 46 per side (exact solve), not 45 | high |
| A-038 | Repetition factor implemented exactly as the brief writes it; a per-base companion column is added | low |
| A-039 | Held-out rules: fixed fraction 10%, fixed count 5, power-based, hybrid | medium |
| A-040 | Pooling: within region, smallest first; no cross-region pooling | medium |
| A-041 | n_train_remaining counts only unrelated people | medium |
| A-042 | Kinship from thinned common SNVs on chr20–22 | medium |
| A-043 | An unrelated set is "near-empty" at ≤ 3 people | medium |
| A-044 | Published spreads come from the team's gate_a.yaml (Pathak et al.); they are not like-for-like with HGDP/1kGP populations | low |
| A-045 | Relative paths resolve against the config file's directory | high |
| A-046 | A mostly-empty region column falls back to the next alias | high |
| A-047 | Wall-clock times go in manifest.json, not in tables | high |
| A-048 | bcftools runs at niceness 10 on the shared server | high |
| A-049 | Published "noise floor" table = null **mean** of max−min, K = 14, p = 0.25 (fitted) | low |
| A-050 | ProteinGym and MaveDB are skipped on the server; only AlphaMissense and ClinVar supply labels | medium |
| A-051 | The already-drawn corpus held-out list is evaluated as it is | medium |
| A-052 | "Observed in a population" = alternate allele count ≥ 1 | high |
| A-053 | Unit of n_i and p = population-variant observation | high |
| A-054 | Labelled variants are stored only below the largest AF bin edge | high |
| A-055 | Samples with no region are excluded from region-level rows | medium |
| A-056 | Multi-allelic records are split per allele | high |
| A-057 | Samples in only one of panel and BCF are excluded | high |
| A-058 | Duplicate label keys: the first row is kept | high |
| A-059 | min_effect is reported as NA when the grid does not reach the power target | high |
| A-060 | Kinship is computed within populations only | medium |
| A-061 | Relatives of held-out people are not removed from the training counts | medium |
| A-062 | The census reads the server's BCFs although their indexes are older than the data | medium |
| A-063 | The existing `ancal` pipeline is kept as a separate package | high |
| A-064 | Package allows Python ≥ 3.11 but pins gvcal's dependencies and targets 3.12 | high |
| A-065 | AF bins use the panel-wide AF, not each population's own AF | low |
| A-066 | Census counts all populations in one `+fill-tags -S` pass per chunk | high |
| A-067 | IDs A-021–A-024 now hold the brief's defaults; the four earlier entries moved to A-063–A-066 | high |
| A-068 | Gate A anchor (AlphaMissense 8.0 pp from a prior internal run) is a second validation target, compared but not tuned to | medium |
| A-069 | 337 GiB and "362 GB" are one dataset; doctor prints both units | high |
| A-070 | The prior test corpora (chr19–22, all autosomes) are not used for any result | high |

---

## Data availability (brief update, 27 Nov 2026)

### A-021 · gnomAD v4.1 is not on disk: AF from the callset, flagged `af_source: internal`
- **Context:** gnomAD v4.1 (~563 GB) is listed as a Gate A input but was not fetched. Fetching, stubbing or simulating it is out of scope.
- **Chose:** every allele frequency comes from the callset itself (`+fill-tags`, A-065). Every table header carries `af_source: internal`. The census and Gate A tables have an `af_source` column. The Gate A description warns that the published predictors' bins used gnomAD AF, so bin definitions are not like-for-like.
- **Why it matters:** for our 78 populations internal AF is the right source, because gnomAD's population labels do not match ours. It matters only for comparisons with published numbers (Gate A), which is where the flag appears.
- **How to revisit:** if gnomAD is ever fetched, add it as an AF source and change `census.af_label`.
- **Confidence:** high.

### A-022 · Recently acquired Arab, Saudi and Korean data are excluded
- **Context:** UAE Arab Pangenome (53 people), Saudi JaSaPaGe (9) and Korean K-PanRef (14) are on the server but deliberately not in the corpus.
- **Chose:** `exclusions` in config lists each with path patterns. Any input path that matches (BCF, label source) is ignored, and `doctor` says so. `panel/excluded_cohorts` reports them in their own table, with `in_census = false`. None of them is a GRCh38 BCF, so none could enter the census anyway.
- **How to revisit:** remove an entry from `exclusions` (and supply it as a callset).
- **Confidence:** high.

### A-023 · Callset on both EBS and `/scratch`: read EBS, note the duplicate
- **Chose:** `callset.bcf` points at the EBS copy. `doctor` reports any same-named BCF under `callset.duplicate_search_dirs` (default `/scratch`) as a duplicate. It also reports amber if the configured callset itself sits on an ephemeral disk.
- **Confidence:** high.

### A-024 · SpliceVarDB and dbNSFP are absent
- **Chose:** both appear as label sources with no path and an explanatory note. They are amber in `doctor` and `labels/label_sources`, and never fatal. Without dbNSFP, the Gate A rows for BayesDel, ClinPred and MetaRNN are "not evaluable".
- **Confidence:** high.

### A-067 · ID renumbering
- **Context:** the updated brief prescribes A-021–A-024. The first version of this file had used those IDs for four of its own decisions, which had not been published outside the repository.
- **Chose:** give the brief its IDs, and move the earlier entries to A-063 (`ancal` kept), A-064 (Python pins), A-065 (panel-wide AF) and A-066 (single-pass census). Every reference in the code, config and docs was updated.
- **Confidence:** high.

### A-068 · The Gate A anchor
- **Context:** a prior internal run reproduced AlphaMissense at 8.0 pp against a published 7.9 pp. The brief treats a large departure from 8.0 as a pipeline problem.
- **Chose:** the Gate A table carries `prior_internal_anchor_pp` and `distance_from_anchor_pp`. `gvcal validate --config <c>` adds the comparison to VALIDATION.md §6. Nothing is tuned toward 8.0. The prior run's grouping, AF source and damaging rule are not documented, and ours differ (internal AF, 78 populations, class-label rule with a top-quartile sensitivity row), so a moderate gap is expected and is reported, not hidden.
- **How to revisit:** `gates.anchor_spread_pp`.
- **Confidence:** medium.

### A-069 · 337 GiB = 362 GB
- **Chose:** treat the two figures as one dataset (337 × 1.0737). `doctor` prints the callset's total in both units. The old server's 22 autosomal BCFs total 337 GiB.
- **Confidence:** high.

### A-070 · Prior test corpora not used
- **Context:** the chr19–22 (400M tokens) and all-autosome (2B tokens) corpora include related people and have no held-out set.
- **Chose:** not read by any stage. They are useful only to cross-check runtimes by hand.
- **Confidence:** high.

## Statistics and gate definitions

### A-001 · Primary spread statistic is max−min
- **Context:** the team has not confirmed which spread statistic is normative.
- **Options:** max−min · population SD · IQR.
- **Chose:** max−min as `spread.primary_statistic`; sd and iqr are computed and reported in every table regardless. The §7.1 search (VALIDATION.md) found max−min is what the earlier analysis used.
- **Why it matters:** this is the highest-impact open question. max−min grows with the number of groups K (×1.42 from K = 14 to 78 at equal n); sd does not (×1.0). Every floor, tolerance and min_effect changes.
- **How to revisit:** `spread.primary_statistic: sd`. Rerun `gvcal spread`, `gvcal gates` (minutes).
- **Confidence:** low.

### A-002 · "Q9" and "B5" are not interpreted
- **Context:** item IDs from a document that was not provided.
- **Options:** guess a meaning · ignore.
- **Chose:** ignore, as the brief instructs. Observation only: the team's `configs/eval/gate_a.yaml` mentions "Q9" as an open decision on whether the headline metric uses the 14-group grouping. Nothing in the toolkit depends on it. The Gate A rule (A-016) applies whatever Q9 decides.
- **Why it matters:** none for the code; it may matter for which grouping the team reports.
- **How to revisit:** n/a.
- **Confidence:** medium.

### A-005 · Damaging = the source's own class label
- **Context:** a predictor's score must become a damaging/not-damaging call.
- **Options:** the published class label · a published score cutoff · the median · a quantile (the team's Gate A metric uses the top quartile).
- **Chose:** per the brief, the class label where one exists, else a published cutoff, else the median. For AlphaMissense, `likely_pathogenic` is damaging, and `likely_benign` and `ambiguous` are labelled not-damaging. For ClinVar, P/LP is damaging and B/LB is not. Every census row records the rule that fired. The Gate A table adds a sensitivity row with the team's top-quartile rule (A-029).
- **Why it matters:** it sets p, and with it the floor. It also changes the *observed* spread a lot. The two rules can differ by several pp in Gate A.
- **How to revisit:** `labels[*].damaging_rule` / `score_quantile`. Rerun `gvcal census` (cached: aggregation only, minutes), `spread`, `gates`.
- **Confidence:** low.

### A-006 · Pooled damaging rate p is measured, with 0.247 as the fallback
- **Context:** the null needs a common rate p.
- **Chose:** p = Σ damaging / Σ labelled over population-variant observations (A-053), for each source and bin. 0.247 is used only when there are no labelled variants, or the rate is 0 or 1. Each null row records which was used.
- **Why it matters:** the floor scales as √(p(1−p)); it is flat near 0.5 and falls off toward 0 and 1.
- **How to revisit:** `spread.p_fallback`.
- **Confidence:** high.

### A-007 · 10,000 iterations
- **Chose:** `spread.iterations` and `effect.iterations` = 10,000. The Monte Carlo SE of a 95th percentile is about 0.5% of its value. A 78 × 10,000 null draw takes about 0.05 s.
- **How to revisit:** `--iterations`.
- **Confidence:** high.

### A-016 · Gate A tolerance = max(2 × null floor95, 1.0 pp)
- **Context:** Gate A asks whether the harness reproduces published spreads.
- **Chose:** the brief's rule, applied per predictor with the floor from *that predictor's* labelled counts. The team's current provisional tolerance is ±0.5 pp (`gate_a.yaml`). The floors in `gates/gate_a_tolerance` show whether 0.5 pp is reachable at all.
- **How to revisit:** `gates.floor_multiplier`, `gates.floor_pp`.
- **Confidence:** medium.

### A-017 · Power target 0.80
- **Chose:** min_effect_pp = smallest Δ with power ≥ 0.80 (`effect.power_target`).
- **Confidence:** high.

### A-026 · Weighted max−min equals unweighted
- **Context:** the brief asks for weighted and unweighted spreads side by side.
- **Options:** max−min has no natural weighted form · invent one (e.g. a weighted 5–95% range).
- **Chose:** weighted sd = √(Σ wᵢ (fᵢ − f̄_w)²) with wᵢ ∝ nᵢ. Weighted iqr uses weighted percentiles. Weighted max−min equals the unweighted one.
- **Why it matters:** only the `weighted = true` rows.
- **Confidence:** medium.

### A-027 · Percentile methods
- **Chose:** unweighted iqr uses numpy's default (linear) interpolation. Weighted percentiles use Hazen plotting positions, which equal `method="hazen"` at equal weights (tested).
- **Confidence:** high.

### A-030 · min_effect criterion = 95th percentile of the paired reduction under Δ = 0
- **Context:** the brief's pseudo-code says "the observed reduction exceeds the null 95th percentile". It defines that percentile as the single-model null floor of §5.2.
- **Options:** (a) compare the reduction with the 95th percentile of the *reduction itself* under no effect, which is the correct one-sided paired test · (b) compare it with the single-model null floor (the literal reading).
- **Chose:** (a) as primary (`min_effect_pp`). (b) is reported as `min_effect_floor_criterion_pp` and `power_floor_criterion`. (b) is far stricter: at 78 small populations it is not reached on the grid at all.
- **Why it matters:** it decides min_effect_pp, item 3.3a.
- **How to revisit:** read the other column; no rerun needed.
- **Confidence:** low.

### A-031 · Alternative model for §5.3
- **Context:** to simulate "the true spread is baseline − Δ" you need a model of how the two models' calls relate.
- **Chose:** the base model's true per-population rates are evenly spaced over [p − S/2, p + S/2], assigned to populations by a seeded random permutation. The adapted model's rates are the base rates shrunk toward p by (S − Δ)/S. Each variant's two calls are correlated with phi coefficient `rho_calls` = 0.8; rows at 0.5 and 0.95 are sensitivity rows. Counts are drawn as a multinomial over the four joint-call cells, which equals the stratified paired bootstrap of variants (tested).
- **Why it matters:** higher call correlation means a smaller paired variance and a smaller min_effect. 0.8 is a guess until base and adapted scores exist; then use the real paired bootstrap (`gates/gate_b_observed`).
- **How to revisit:** `effect.rho_calls`.
- **Confidence:** low.

### A-032 · Base model's true spread = 7.9 pp
- **Context:** the base model's (Evo2) true spread is unknown.
- **Chose:** AlphaMissense's published 7.9 pp. The team's `gate_b.yaml` says 7.9 is "what any Gate B effect size should be compared against".
- **Why it matters:** with max−min, power depends on where the extremes sit, so the baseline changes the curve somewhat. Δ is the main driver.
- **How to revisit:** `effect.baseline_spread_pp`, or the observed AlphaMissense spread in `spread/observed_spread`.
- **Confidence:** low.

### A-049 · The published noise-floor table is the null mean of max−min (K = 14, p = 0.25)
- **Context:** brief §7.1. The table 6.57 / 4.67 / 3.29 / 2.08 / 1.47 / 0.65 pp.
- **Found:** the null **mean** of max−min at K = 14 and p = 0.247 reproduces all six within 2%. The 95th percentile does not (about 40% higher). With p free, 51 of 108 candidate definitions fit within 2%, so the table alone cannot identify the statistic. The joint fit to all four columns of the source table (`gv-foundation-model/docs/GATE_B_PROTOCOL.md` §2: headline, parenthesised p95, and the 8-group pair) selects max−min/mean/K = 14 and rules out scaled SD.
- **Chose:** adopt this as the working definition. Logged low, as the brief requires for a fitted definition. The source document's own wording ("25% baseline damaging rate") supports it.
- **Why it matters:** the earlier analysis called the *mean* "the noise floor". This toolkit's floor is the 95th percentile, about 1.4× higher. Anyone comparing the two must not mix them.
- **How to revisit:** `gvcal validate` (10 s).
- **Confidence:** low.

### A-059 · min_effect is NA when the grid does not reach the target
- **Chose:** no extrapolation beyond `effect.delta_max_pp` (5 pp). NA means "not detectable with ≤ 5 pp".
- **How to revisit:** raise `effect.delta_max_pp`.
- **Confidence:** high.

## Data, populations and the census

### A-003 · Population label = `hgdp_tgp_meta.Population` (78 levels)
- **Context:** the team says 78 populations; the source papers say 80.
- **Found:** both are in the metadata. `hgdp_tgp_meta.Population` has 78 labels: it merges NorthernHan into Han, and PapuanHighlands and PapuanSepik into Papuan (found in the `ancal` work, D-014). The newer `population` column has 80. The team's corpus config (`adaptation_v0.yaml`, ADR-017) uses `hgdp_tgp_meta.Population`.
- **Chose:** the 78-label column in `config/example-local.yaml`. `gvcal panel` reports the count each label column gives (`panel/alternative_labels`). The final report shows the count prominently.
- **Why it matters:** three more, smaller groups in the 80-label version raise the max−min floor.
- **How to revisit:** `panel.columns.population: population`.
- **Confidence:** medium.

### A-004 · Rare bin AF < 0.001, with sensitivity bins
- **Context:** the team will confirm the real bin edges. Note that the team's `gate_b.yaml` defines `rare` as 1e-4 ≤ AF < 1e-3 in **gnomAD** frequencies over 807,162 people. Those frequencies are not on the server.
- **Chose:** the brief's default `rare` = [0, 0.001), plus `lt_0.01` and `lt_0.0001`, on the panel's own AF (A-065). With about 4,091 people a singleton has AF 1.2e-4, so `lt_0.0001` is **structurally empty**. It is kept and reported so that the gap is visible, not hidden.
- **Why it matters:** the bin sets the labelled count per population, and so every floor.
- **How to revisit:** `census.af_bins`. A rerun of `gvcal census` re-reads the BCFs (a new cache signature), so allow the full census time.
- **Confidence:** medium.

### A-065 · AF bins use the panel-wide AF
- **Context:** the brief's census pipeline recomputes AF inside each population's samples.
- **Problem:** a population of 6 people has AN = 12, so its smallest non-zero AF is 0.083. A within-population AF < 0.001 bin would be **empty for every observed variant in every small population**. Rare variants in small populations are exactly the ones that matter.
- **Chose:** `census.af_source: global`. The bin is decided by the AF over all panel samples. A variant counts for a population when it is observed there (A-052). `af_source: population` remains available.
- **Why it matters:** it changes every labelled count.
- **How to revisit:** `census.af_source`.
- **Confidence:** low.

### A-066 · One `+fill-tags -S` pass per chunk, not one pipeline per population
- **Context:** the brief gives a per-population `view -S | +fill-tags | query` pipeline. Run 78 times over 337 GB, that is about 26 TB of decompression.
- **Chose:** a single pass per 10 Mb chunk that computes AC/AN for every population at once (`+fill-tags -S groups.tsv`), parallelised over chunks with a worker pool of 8. `tests/test_gvcal_pipeline.py::test_grouped_pass_equals_briefs_per_population_pipeline` checks that it gives exactly the per-population pipeline's AC and AN. The approach comes from the `ancal` pipeline (D-042).
- **Confidence:** high.

### A-025 · Autosomes only
- **Chose:** chr1–22. chrX needs ploidy-aware allele numbers (hemizygous males), and `usable_genome_bases` is autosomal.
- **How to revisit:** add chrX to `callset.chromosomes`.
- **Confidence:** medium.

### A-028 · "The 26 larger populations" = top 26 by labelled-variant count
- **Options:** the 26 1000 Genomes populations (the earlier plan) · the 26 with the most labelled variants.
- **Chose:** the latter, which is generic and needs no component column. In practice they are mostly the 1kGP populations (53–120 people each).
- **How to revisit:** `spread.large_k`.
- **Confidence:** medium.

### A-029 · Gate A bin and the team's metric
- **Context:** the team's Gate A metric (`gate_a.yaml`): missense, 0.001 ≤ AF < 0.01, damaging = top quartile of the rank-normalised scores.
- **Chose:** `gates.gate_a_bin` = [0.001, 0.01) on panel AF, with the class-label rule (A-005) as primary. A sensitivity row recomputes damaging calls as the top quartile of AlphaMissense scores over the bin's variants, which is the team's rule. AlphaMissense rows are missense by construction.
- **Confidence:** medium.

### A-044 · Published spreads and their comparability
- **Context:** Gate A needs published spreads per predictor. The brief gives only the range "5.7–6.9 pp".
- **Found:** the team's `gate_a.yaml`: AlphaMissense 7.9, BayesDel 23.2, ClinPred 30.3, MetaRNN 34.0 pp (Pathak et al., bioRxiv 2024.05.20.594987). Its population-free reference points (GEMME 5.7, popEVE 5.8, CPT-1 6.7, ESM-1b 6.9) are the brief's 5.7–6.9.
- **Chose:** those four targets. Only AlphaMissense has scores on the server; the other three come from dbNSFP, which is not present, so they are "not evaluable".
- **Caveat:** the published values are over 14 gnomAD/MCPS/SG10K groups. Ours are over HGDP/1kGP populations (or 7 regions). A "pass" means the harness gives a spread in the same range, not an exact reproduction.
- **How to revisit:** `gates.published`.
- **Confidence:** low.

### A-033 · ClinVar subset
- **Chose:** records whose CLNSIG is P, LP or P/LP (positive) or B, LB or B/LB (negative), with `missense_variant` in INFO/MC, at any review status. Conflicting, VUS and other classes are dropped. One allele per record.
- **How to revisit:** `labels[clinvar].damaging_classes`, `benign_classes`, `consequence_filter`.
- **Confidence:** medium.

### A-050 · ProteinGym and MaveDB skipped on the server
- **Found:** the server's ProteinGym file is a zip of DMS CSVs keyed by protein change and UniProt *entry name*, with no genomic coordinates. The MaveDB file is a JSON listing of score sets with no variant scores.
- **Chose:** both are skipped (amber), with the reason in `labels/label_sources`. ProteinGym can be placed on GRCh38 through AlphaMissense's protein index once an entry-name → accession table is supplied (`labels[proteingym].uniprot_map`). That mapping is implemented but needs the table, which cannot be fetched at run time (no network).
- **Confidence:** medium.

### A-052 · Observed = AC ≥ 1 in the population
- **Confidence:** high.

### A-053 · Unit = population-variant observation
- **Chose:** nᵢ = labelled variants observed in population i. A variant observed in several populations counts once in each, as the brief defines the spread. Region rows count each variant once per region; pooled AUROC counts distinct variants.
- **Confidence:** high.

### A-054 · Labelled variants stored below the largest bin edge
- **Chose:** the census keeps per-variant membership only for labelled variants with panel AF below the largest `af_bins` upper edge (memory). Counts of *all* variants are kept for every bin plus an `any_af` row.
- **Confidence:** high.

### A-055 · No region: excluded from region rows
- **Chose:** samples whose region is missing get `UNKNOWN`. They count in population rows, but `UNKNOWN` is left out of region-level nulls.
- **Confidence:** medium.

### A-056 · Multi-allelic records split per allele
- **Chose:** each ALT is counted separately. Other ALTs count as non-alternate, so AN stays the full allele number.
- **Confidence:** high.

### A-057 · Orphan samples excluded
- **Chose:** only samples in the panel ∩ keep list ∩ BCF are used. Orphans are listed in `panel/orphans`.
- **Confidence:** high.

### A-058 · Duplicate label keys
- **Chose:** the first row by (pos, ref, alt) is kept.
- **Confidence:** high.

### A-062 · The BCF indexes are older than the data files
- **Found:** bcftools warns "the index file is older than the data file" for the server BCFs. Their mtimes differ by minutes, from one copy on 25 Nov 2026.
- **Chose:** read them. Index and data come from the same download, and a wrong index would produce region errors, not wrong counts silently. `doctor` reports it amber.
- **Confidence:** medium.

### A-018 · Chromosome naming
- **Chose:** everything normalised to `chr1`…`chr22`, `chrX`, `chrM`. ClinVar's `1`…`22` are renamed on read, and `labels/label_sources` says so.
- **Confidence:** high.

### A-019 · Missing label sources
- **Chose:** skip, record amber, continue. Zero overlap after the repairs (chromosome prefix, position ±1, REF/ALT swap; build mismatch is detected through REF agreement with the reference) drops the source red. Each repair is logged as a run-time decision at low confidence.
- **Confidence:** high.

## Held-out sizing and the membership test

### A-010 · tokens_per_population = 385e6
- **Found:** the corpus config (`adaptation_v0.yaml`, 25 Nov 2026) says "30B ... at 78 equal-weight populations that is about 385M tokens each".
- **Confidence:** high.

### A-011 · context_length = 1024, though the corpus uses 8,192
- **Context:** the brief's default is 1,024, "the model's window". The corpus configs on the server use `sequence_length: 8192` (Evo2 7B), and the held-out build tiles 8,192-bp windows.
- **Chose:** 1,024 (`power.context_length`), as the brief specifies. Every held-out row also carries `repetition_factor_ctx8192`. The repetition factor is linear in context length, so the two differ by 8×.
- **Why it matters:** the repetition factor is the memorisation-risk number next to every held-out proposal.
- **How to revisit:** `power.context_length: 8192`.
- **Confidence:** low.

### A-012 · usable_genome_bases = 2.875e9
- **Chose:** the brief's autosomal, N-masked approximation. It only scales the repetition factor.
- **Confidence:** medium.

### A-013 · T3 threshold 0.60
- **Found:** the leakage protocol calls 0.60 "a working number".
- **How to revisit:** `power.t3_threshold`. `power/t3_requirement` tabulates 0.55–0.70.
- **Confidence:** medium.

### A-036 · One-sided bound for T3
- **Context:** "upper bound of a 95% confidence interval" could mean the upper end of a two-sided 95% CI (z = 1.96) or a one-sided 95% bound (z = 1.645). The brief's formula uses 1.645.
- **Chose:** one-sided, as in the formula: 46 per side. The two-sided requirement, 65 per side, is reported beside it.
- **How to revisit:** `power.t3_two_sided: true`.
- **Confidence:** medium.

### A-037 · 46 per side, not 45
- **Found:** solved exactly, SE(45) = 0.06120 gives 0.5 + 1.645 × 0.06120 = 0.6007, which fails. SE(46) = 0.06052 gives 0.5996, which passes. The brief's "≈ 45" comes from rounding the SE condition.
- **Confidence:** high.

### A-038 · Repetition factor, implemented as written
- **Context:** the brief's formula is tokens / (n × bases / context_length). With 385e6 tokens, 40 people and 1,024-token windows it gives 3.4. If each token were one base, each base would be seen tokens / (n × bases × 2) = 0.0017 times.
- **Chose:** implement the brief's formula exactly (`repetition_factor`). Add `genome_passes_per_haplotype` = tokens / (n × bases × 2) beside it, so a reader can see which interpretation they need. The brief's formula reads as "draws per distinct window start" if one corpus draw is one window.
- **Why it matters:** these differ by orders of magnitude. Do not quote one without saying which.
- **Confidence:** low.

### A-039 · Held-out rules
- **Chose:** fixed_fraction = 10% of unrelated people. fixed_count = 5, capped at half the population; the existing corpus list holds about 5 per population. power_based = 46 if the population can supply 92 unrelated people, else 0. hybrid = power_based where possible, else a size-proportional share of its pooled stratum's 46.
- **How to revisit:** `power.holdout.fixed_fraction`, `fixed_count`.
- **Confidence:** medium.

### A-040 · Pooling within region
- **Chose:** under-powered populations are pooled within their region, smallest first, until each stratum has ≥ 92 unrelated people. A remainder joins the region's last stratum. A region whose under-powered populations together fall short is flagged `powered = false`. There is no cross-region pooling: that would mix ancestries in the membership test.
- **Confidence:** medium.

### A-041 · n_train_remaining counts unrelated people
- **Found:** the corpus config trains on "3,387 unrelated people".
- **Chose:** `power.holdout.train_pool: unrelated`; `total` is available.
- **Confidence:** medium.

### A-051 · The already-drawn held-out list
- **Found:** a corpus was built on 26 Nov 2026 (`runs/20261126-corpus-cd6d434b`). Its held-out list has 321 people in 59 populations, about 5 per population.
- **Chose:** evaluate it as it is (`power/existing_holdout`): per population, can T3 pass with that many people on each side? This answers "is the irreversible step already taken, and with what power?".
- **Confidence:** medium.

### A-061 · Relatives of held-out people
- **Context:** a held-out person's relative left in training leaks part of their genome.
- **Chose:** held-out people are drawn from the unrelated set, but n_train_remaining does not subtract held-out people's relatives (the toolkit does not choose individuals). `kinship/related_pairs` lists them.
- **Confidence:** medium.

### A-014 · Base AUROC 0.8 · A-015 · Margins 0.01/0.02/0.05
- **Chose:** the brief's values; the team's `gate_b.yaml` uses the same framing.
- **Confidence:** medium (A-014), high (A-015).

### A-034 · Paired ΔAUROC SE from simulated scores
- **Context:** no model scores exist yet (A-020).
- **Chose:** for each group's ClinVar positives and negatives, simulate two models with true AUROC 0.8 and within-class score correlation 0.8 (equal-variance binormal). Estimate the SE of ΔAUROC by the stratified paired bootstrap (2,000 resamples). With real scores, `gates/gate_b_observed` replaces this with the actual paired bootstrap.
- **Why it matters:** the paired SE falls with correlation. At 0.8 it is roughly 0.45× the unpaired SE.
- **How to revisit:** `power.auroc_score_rho`.
- **Confidence:** low.

### A-035 · When a margin is "resolvable"
- **Chose:** a margin m is resolvable when m ≥ (z₀.₉₇₅ + z₀.₈₀) × paired SE = 2.80 × SE. That is the non-inferiority test's power at one-sided 2.5% with true Δ = 0. Each verdict also says whether the *unpaired* SE would have resolved it, so the team can see the cost of using the wrong SE.
- **Confidence:** medium.

## Kinship

### A-008 · Third-degree cutoff · A-009 · Greedy maximal independent set
- **Chose:** related means φ ≥ 0.0442. The unrelated set is built by repeatedly removing the sample with the most related partners (ties by ID), then adding back any removed sample with no related partner left. It is maximal but not guaranteed maximum; every output says so.
- **Confidence:** high (A-008), medium (A-009).

### A-042 · Kinship SNVs
- **Context:** plink2 is not installed on the server, so the built-in KING-robust estimator is used.
- **Chose:** biallelic SNVs with 0.05 ≤ INFO/AF ≤ 0.95 on chr20–22, thinned to ≥ 2 kb apart and capped at 200,000. That is enough for third-degree resolution, at a fraction of a genome-wide pass. Robust estimator, within population.
- **How to revisit:** `kinship.regions`, `min_af`, `min_spacing_bp`; install plink2 for `method: auto` to pick it up.
- **Confidence:** medium.

### A-043 · Near-empty
- **Chose:** an unrelated set of ≤ 3 people is flagged `unrelated_set_near_empty`. That is too few for any per-population test.
- **Confidence:** medium.

### A-060 · Within population only
- **Chose:** relatedness across populations is not computed. It is rare, and the held-out sets are per population.
- **Confidence:** medium.

## Engineering

### A-020 · Model scores absent
- **Chose:** `gates/gate_b_observed` is a placeholder row that says so. The code path (paired bootstrap of spread reduction, ΔAUROC on ClinVar) is implemented and runs once `model_scores.base` and `.adapted` are set.
- **Confidence:** high.

### A-063 · `ancal` kept
- **Context:** the repository already held `ancal`, a reviewed pipeline for a different deliverable (AVI data readiness). It does not conflict with this brief.
- **Chose:** keep it untouched; add `gvcal` beside it (INVENTORY.md).
- **Confidence:** high.

### A-064 · Python version and pins
- **Chose:** `gvcal`'s dependencies are pinned in `pyproject.toml` and `environment-gvcal.yml`, which uses Python 3.12. `requires-python >= 3.11` so the existing `ancal` env (3.11) can still install the package.
- **Confidence:** high.

### A-045 · Relative paths
- **Chose:** relative paths in a config file resolve against that file's directory; `--out` resolves against the current directory.
- **Confidence:** high.

### A-046 · Region column fallback
- **Found:** in the server metadata, `region` is `NA` for 3,229 of 4,150 samples.
- **Chose:** the example config names `hgdp_tgp_meta.Genetic.region` explicitly. Generically, a region column that is more than 50% missing falls back to the next alias, and the panel notes record the switch.
- **Confidence:** high.

### A-047 · Timings in the manifest
- **Context:** the brief wants wall-clock time in every provenance header *and* byte-identical reruns.
- **Chose:** tables carry the deterministic header (inputs with size, mtime and checksum; config hash; git commit; seed) plus a pointer to `manifest.json`. The manifest holds start, end and duration.
- **Confidence:** high.

### A-048 · Niceness on the shared server
- **Found:** a GPU training job is running on the server.
- **Chose:** bcftools workers run under `nice -n 10` (`census.nice`), so the census does not starve the training job's data loaders.
- **Confidence:** high.
