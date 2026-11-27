"""Configuration: typed dataclasses, loaded from YAML and validated.

The dataclass defaults *are* the defaults. ``config/default.yaml`` mirrors them (a test checks
that the two agree), and a user config only needs the keys it changes. Relative paths are
resolved against the directory of the config file that names them (ASSUMPTIONS.md A-045).
Every knob that encodes a judgement call names its ASSUMPTIONS.md entry.
"""

from __future__ import annotations

import copy
import dataclasses
import hashlib
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, get_args, get_origin, get_type_hints

import yaml

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


class ConfigError(ValueError):
    """The configuration cannot be used as written."""


@dataclass
class AFBin:
    """A half-open allele-frequency interval [lo, hi). Bins may overlap (sensitivity rows)."""

    name: str = ""
    lo: float = 0.0
    hi: float = 1.0


@dataclass
class PanelConfig:
    path: str | None = None
    # Explicit column names for sample_id / population / region; unset ones are auto-detected.
    columns: dict[str, str] = field(default_factory=dict)
    # Optional list of sample IDs to keep (first column, '#' comments allowed).
    keep_list: str | None = None
    # Extra population-label columns whose level counts are reported next to the chosen one
    # (A-003: 78 vs 80 populations).
    alternative_population_columns: list[str] = field(
        default_factory=lambda: ["population", "hgdp_tgp_meta.Population", "original_population"]
    )
    # If the resolved region column is mostly missing, fall back to the next alias (A-046).
    max_region_missing_fraction: float = 0.5


@dataclass
class CallsetConfig:
    # A path, or a template containing "{chrom}" (one BCF per chromosome).
    bcf: str | None = None
    chromosomes: list[str] = field(default_factory=lambda: list(AUTOSOMES))  # A-025
    # A-023: an older copy of the callset may sit on /scratch. doctor looks for same-named
    # files here and reports the duplicate; the configured (EBS) path is always the one read.
    duplicate_search_dirs: list[str] = field(default_factory=lambda: ["/scratch"])


@dataclass
class Exclusion:
    """Data deliberately kept out of the census (A-022). Matched against every input path."""

    name: str = ""
    patterns: list[str] = field(default_factory=list)  # case-insensitive substrings of a path
    path: str | None = None  # where it lives, if known: reported separately, never read
    people: int = 0
    reason: str = ""


def _default_exclusions() -> list[Exclusion]:
    return [
        Exclusion("UAE Arab Pangenome", ["arab_pangenome", "prjna1108179"], None, 53,
                  "complete assemblies; needs alignment to GRCh38; commercial-use terms unconfirmed; may become a test set"),
        Exclusion("Saudi (JaSaPaGe)", ["jasapage", "prjdb19680"], None, 9,
                  "complete assemblies; same alignment and licensing caveats"),
        Exclusion("Korean (K-PanRef)", ["kpanref", "k-panref"], None, 14,
                  "summary variant file on T2T-CHM13, not GRCh38; not usable as is"),
    ]


@dataclass
class LabelSource:
    name: str = ""
    kind: str = "table"  # alphamissense | clinvar | proteingym | mavedb | table
    path: str | None = None
    enabled: bool = True
    eval_only: bool = False  # forced True for kind == clinvar (§2.2)
    columns: dict[str, str] = field(default_factory=dict)
    # A-005: class_label | score_cutoff | median | quantile
    damaging_rule: str = "class_label"
    damaging_classes: list[str] = field(default_factory=list)
    benign_classes: list[str] = field(default_factory=list)
    score_cutoff: float | None = None
    score_quantile: float | None = None
    higher_is_damaging: bool = True
    # ClinVar: keep records whose molecular consequence (INFO/MC) contains this (A-033).
    consequence_filter: str | None = None
    # ProteinGym: TSV mapping UniProt entry name -> accession, needed to place it on GRCh38.
    uniprot_map: str | None = None
    # Shown when the source is skipped (e.g. why it is unavailable).
    note: str = ""


def _default_labels() -> list[LabelSource]:
    return [
        LabelSource(
            name="alphamissense",
            kind="alphamissense",
            damaging_rule="class_label",
            damaging_classes=["likely_pathogenic"],
            benign_classes=["likely_benign", "ambiguous"],
        ),
        LabelSource(
            name="clinvar",
            kind="clinvar",
            eval_only=True,
            damaging_rule="class_label",
            damaging_classes=["Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"],
            benign_classes=["Benign", "Likely_benign", "Benign/Likely_benign"],
            consequence_filter="missense_variant",
        ),
        LabelSource(
            name="proteingym",
            kind="proteingym",
            damaging_rule="class_label",
            damaging_classes=["0"],
            benign_classes=["1"],
        ),
        LabelSource(name="mavedb", kind="mavedb"),
        # A-024: referenced by the team but licence-gated and not fetchable; skipped into amber.
        LabelSource(name="splicevardb", kind="table", note="licence-gated / manual download; not on disk (A-024)"),
        LabelSource(name="dbnsfp", kind="table", note="licence-gated / manual download; not on disk (A-024). "
                    "Would supply BayesDel, ClinPred and MetaRNN for Gate A"),
    ]


@dataclass
class ModelScoresConfig:
    """Per-variant scores from the base and adapted models (not available yet, A-020)."""

    base: str | None = None
    adapted: str | None = None
    columns: dict[str, str] = field(default_factory=dict)
    higher_is_damaging: bool = True
    # How a score becomes a damaging call: quantile of the base model's scores over the
    # evaluation variants (applied to both models), or a fixed cutoff.
    call_rule: str = "quantile"
    call_quantile: float = 0.75
    call_cutoff: float | None = None


@dataclass
class CensusConfig:
    workers: int = 8
    chunk_bp: int = 10_000_000
    af_source: str = "global"  # global | population (A-065)
    af_bins: list[AFBin] = field(
        default_factory=lambda: [
            AFBin("rare", 0.0, 0.001),  # A-004 primary
            AFBin("lt_0.01", 0.0, 0.01),  # A-004 sensitivity
            AFBin("lt_0.0001", 0.0, 0.0001),  # A-004 sensitivity
            AFBin("gate_a_window", 0.001, 0.01),  # A-029: the team's Gate A metric window
        ]
    )
    primary_bin: str = "rare"
    # A-021: every AF in this toolkit comes from the callset itself (gnomAD v4.1 is not on disk).
    # The label is written into every table header and the Gate A table.
    af_label: str = "internal"
    bcftools: str = "bcftools"
    nice: int = 10  # niceness of bcftools workers (shared server, A-048)


@dataclass
class SpreadConfig:
    primary_statistic: str = "max_min"  # A-001
    iterations: int = 10_000  # A-007
    p_fallback: float = 0.247  # A-006
    large_k: int = 26  # configuration 2 (A-028)
    cutoffs: list[int] | None = None  # None = automatic log-spaced grid
    primary_source: str = "alphamissense"
    illustrative_k: list[int] = field(default_factory=lambda: [7, 8, 14, 26, 78, 80])
    illustrative_n: list[int] = field(default_factory=lambda: [100, 250, 500, 1000, 2000, 5000, 10000, 50000])


@dataclass
class EffectConfig:
    """§5.3: minimum detectable spread reduction (A-017, A-030, A-031, A-032)."""

    delta_min_pp: float = 0.1
    delta_max_pp: float = 5.0
    delta_step_pp: float = 0.1
    baseline_spread_pp: float = 7.9  # A-032
    rho_calls: list[float] = field(default_factory=lambda: [0.8, 0.5, 0.95])  # first = primary
    power_target: float = 0.80  # A-017
    alpha: float = 0.05
    iterations: int = 10_000


@dataclass
class HoldoutConfig:
    fixed_fraction: float = 0.10  # A-039
    fixed_count: int = 5  # A-039
    train_pool: str = "unrelated"  # total | unrelated (A-041)
    # An already-drawn held-out list to evaluate (TSV with sample and population columns).
    existing: str | None = None
    existing_columns: dict[str, str] = field(default_factory=dict)


@dataclass
class PowerConfig:
    t3_threshold: float = 0.60  # A-013
    t3_confidence: float = 0.95
    t3_two_sided: bool = False  # A-036
    base_auroc: float = 0.80  # A-014
    margins: list[float] = field(default_factory=lambda: [0.01, 0.02, 0.05])  # A-015
    auroc_score_rho: float = 0.80  # A-034
    auroc_bootstrap_iterations: int = 2_000  # A-034
    tokens_per_population: float = 385e6  # A-010
    context_length: float = 1024  # A-011
    context_length_sensitivity: list[float] = field(default_factory=lambda: [8192.0])  # A-011
    usable_genome_bases: float = 2.875e9  # A-012
    holdout: HoldoutConfig = field(default_factory=HoldoutConfig)


@dataclass
class KinshipConfig:
    method: str = "auto"  # auto | plink2 | king_numpy
    plink2: str = "plink2"
    cutoff: float = 0.0442  # A-008
    regions: list[str] = field(default_factory=lambda: ["chr20", "chr21", "chr22"])  # A-042
    min_af: float = 0.05
    min_spacing_bp: int = 2_000
    max_snps: int = 200_000
    near_empty_max: int = 3  # A-043


@dataclass
class PublishedSpread:
    predictor: str = ""
    published_spread_pp: float = 0.0
    label_source: str | None = None
    source: str = ""


@dataclass
class GatesConfig:
    floor_multiplier: float = 2.0  # A-016
    floor_pp: float = 1.0  # A-016
    gate_a_bin: str = "gate_a_window"  # A-029
    # Second validation target (brief §6.7): a prior internal run reproduced AlphaMissense at 8.0 pp.
    anchor_predictor: str = "AlphaMissense"
    anchor_spread_pp: float = 8.0
    published: list[PublishedSpread] = field(  # A-044
        default_factory=lambda: [
            PublishedSpread("AlphaMissense", 7.9, "alphamissense", "Pathak et al. bioRxiv 2024.05.20.594987"),
            PublishedSpread("BayesDel", 23.2, None, "Pathak et al. bioRxiv 2024.05.20.594987"),
            PublishedSpread("ClinPred", 30.3, None, "Pathak et al. bioRxiv 2024.05.20.594987"),
            PublishedSpread("MetaRNN", 34.0, None, "Pathak et al. bioRxiv 2024.05.20.594987"),
        ]
    )


@dataclass
class GuardsConfig:
    training_patterns: list[str] = field(default_factory=lambda: ["corpus", "train", "adapt"])
    ephemeral_prefixes: list[str] = field(
        default_factory=lambda: ["/scratch", "/mnt/nvme", "/tmp", "/opt/dlami/nvme", "/dev/shm", "/var/tmp", "/run/user", "/private/tmp", "/private/var/folders"]
    )
    # Only for tests and throwaway runs. Never set on the server.
    allow_ephemeral_output: bool = False


@dataclass
class Config:
    out_dir: str = "./gvcal_out"
    seed: int = 20261127
    reference_fasta: str | None = None
    panel: PanelConfig = field(default_factory=PanelConfig)
    callset: CallsetConfig = field(default_factory=CallsetConfig)
    labels: list[LabelSource] = field(default_factory=_default_labels)
    model_scores: ModelScoresConfig = field(default_factory=ModelScoresConfig)
    census: CensusConfig = field(default_factory=CensusConfig)
    spread: SpreadConfig = field(default_factory=SpreadConfig)
    effect: EffectConfig = field(default_factory=EffectConfig)
    power: PowerConfig = field(default_factory=PowerConfig)
    kinship: KinshipConfig = field(default_factory=KinshipConfig)
    gates: GatesConfig = field(default_factory=GatesConfig)
    exclusions: list[Exclusion] = field(default_factory=_default_exclusions)
    guards: GuardsConfig = field(default_factory=GuardsConfig)

    # Not configuration: where the config came from (set by ``load``).
    source_path: str | None = field(default=None, compare=False, repr=False)
    warnings: list[str] = field(default_factory=list, compare=False, repr=False)

    # ---- helpers -----------------------------------------------------------------------

    def label(self, name: str) -> LabelSource | None:
        return next((s for s in self.labels if s.name == name), None)

    def eval_only_sources(self) -> set[str]:
        return {s.name for s in self.labels if s.eval_only or s.kind == "clinvar"}

    def excluded_by(self, path: str | None) -> Exclusion | None:
        """The exclusion (A-022) whose pattern appears in ``path``, if any."""
        if not path:
            return None
        low = str(path).lower()
        for e in self.exclusions:
            if any(p.lower() in low for p in e.patterns if p) or (e.path and low.startswith(str(e.path).lower())):
                return e
        return None

    def bin(self, name: str) -> AFBin | None:
        return next((b for b in self.census.af_bins if b.name == name), None)

    def bcf_for(self, chrom: str) -> str | None:
        if not self.callset.bcf:
            return None
        return self.callset.bcf.replace("{chrom}", chrom) if "{chrom}" in self.callset.bcf else self.callset.bcf

    def input_paths(self) -> dict[str, str]:
        """Every configured input path, keyed by role (for provenance and the read-only guard)."""
        out: dict[str, str] = {}
        if self.panel.path:
            out["panel"] = self.panel.path
        if self.panel.keep_list:
            out["panel_keep_list"] = self.panel.keep_list
        if self.reference_fasta:
            out["reference_fasta"] = self.reference_fasta
        for chrom in self.callset.chromosomes:
            b = self.bcf_for(chrom)
            if b:
                out[f"bcf:{chrom}"] = b
        for s in self.labels:
            if s.enabled and s.path:
                out[f"label:{s.name}"] = s.path
            if s.enabled and s.uniprot_map:
                out[f"label:{s.name}:uniprot_map"] = s.uniprot_map
        for k in ("base", "adapted"):
            v = getattr(self.model_scores, k)
            if v:
                out[f"model_scores:{k}"] = v
        if self.power.holdout.existing:
            out["existing_holdout"] = self.power.holdout.existing
        return out

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d.pop("source_path", None)
        d.pop("warnings", None)
        return d

    def sha256(self) -> str:
        """Hash of every setting that can change a result (out_dir excluded: it moves results, not changes them)."""
        d = self.to_dict()
        d.pop("out_dir", None)
        return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()


# --------------------------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------------------------

_PATH_KEYS = {"path", "keep_list", "bcf", "reference_fasta", "uniprot_map", "base", "adapted", "existing", "out_dir"}


def _build(cls, data: Any, where: str, warnings: list[str]):
    """Recursively build dataclass ``cls`` from plain YAML data, warning on unknown keys."""
    if data is None:
        return cls()
    if not isinstance(data, dict):
        raise ConfigError(f"{where}: expected a mapping, got {type(data).__name__}")
    hints = get_type_hints(cls)
    names = {f.name for f in dataclasses.fields(cls) if f.init and f.name not in ("source_path", "warnings")}
    kwargs = {}
    for key, value in data.items():
        if key not in names:
            warnings.append(f"{where}.{key}: unknown key, ignored")
            continue
        kwargs[key] = _coerce(hints[key], value, f"{where}.{key}", warnings)
    return cls(**kwargs)


def _coerce(tp, value, where: str, warnings: list[str]):
    origin = get_origin(tp)
    args = get_args(tp)
    if value is None:
        if type(None) in args or tp is Any:
            return None
        if dataclasses.is_dataclass(tp):
            return tp()
        raise ConfigError(f"{where}: may not be null")
    if origin is type(None) or (args and type(None) in args):  # Optional[X]
        inner = [a for a in args if a is not type(None)][0]
        return _coerce(inner, value, where, warnings)
    if dataclasses.is_dataclass(tp):
        return _build(tp, value, where, warnings)
    if origin is list:
        if not isinstance(value, list):
            raise ConfigError(f"{where}: expected a list")
        return [_coerce(args[0], v, f"{where}[{i}]", warnings) for i, v in enumerate(value)]
    if origin is dict:
        if not isinstance(value, dict):
            raise ConfigError(f"{where}: expected a mapping")
        return {str(k): str(v) for k, v in value.items()}
    if tp is bool:
        if not isinstance(value, bool):
            raise ConfigError(f"{where}: expected true/false, got {value!r}")
        return value
    if tp is int:
        if isinstance(value, bool) or not isinstance(value, (int, float)) or int(value) != value:
            raise ConfigError(f"{where}: expected an integer, got {value!r}")
        return int(value)
    if tp is float:
        if isinstance(value, bool):
            raise ConfigError(f"{where}: expected a number, got {value!r}")
        try:
            return float(value)
        except (TypeError, ValueError):
            raise ConfigError(f"{where}: expected a number, got {value!r}") from None
    if tp is str:
        return str(value)
    return value


def _resolve_paths(obj, base: Path) -> None:
    """Make relative input paths absolute, relative to the config file's directory."""
    if dataclasses.is_dataclass(obj):
        for f in dataclasses.fields(obj):
            v = getattr(obj, f.name)
            if f.name in _PATH_KEYS and isinstance(v, str) and v:
                p = Path(v).expanduser()
                if not p.is_absolute():
                    setattr(obj, f.name, str((base / p).resolve()) if "{chrom}" not in v else str(base / p))
                else:
                    setattr(obj, f.name, str(p))
            else:
                _resolve_paths(v, base)
    elif isinstance(obj, list):
        for v in obj:
            _resolve_paths(v, base)


def _merge_labels(defaults: list[LabelSource], given: list[dict]) -> list[dict]:
    """Label sources in a user config override the default source of the same name, field by field."""
    by_name = {s.name: dataclasses.asdict(s) for s in defaults}
    order = [s.name for s in defaults]
    for item in given or []:
        if not isinstance(item, dict) or "name" not in item:
            raise ConfigError("labels: every entry needs a name")
        base = by_name.get(item["name"], {})
        merged = {**base, **item}
        if item["name"] not in by_name:
            order.append(item["name"])
        by_name[item["name"]] = merged
    return [by_name[n] for n in order]


def validate(cfg: Config) -> None:
    """Semantic checks. Raises ConfigError for anything that would make results meaningless."""
    errs = []
    if cfg.spread.primary_statistic not in ("max_min", "sd", "iqr"):
        errs.append(f"spread.primary_statistic must be max_min, sd or iqr, not {cfg.spread.primary_statistic!r}")
    if cfg.census.af_source not in ("global", "population"):
        errs.append("census.af_source must be global or population")
    names = [b.name for b in cfg.census.af_bins]
    if len(set(names)) != len(names):
        errs.append("census.af_bins: bin names must be unique")
    for b in cfg.census.af_bins:
        if not (0.0 <= b.lo < b.hi <= 1.0):
            errs.append(f"census.af_bins.{b.name}: need 0 <= lo < hi <= 1")
    if cfg.census.primary_bin not in names:
        errs.append(f"census.primary_bin {cfg.census.primary_bin!r} is not one of the bins")
    if cfg.gates.gate_a_bin not in names:
        errs.append(f"gates.gate_a_bin {cfg.gates.gate_a_bin!r} is not one of the bins")
    if not 0 < cfg.spread.p_fallback < 1:
        errs.append("spread.p_fallback must be in (0, 1)")
    if not 0.5 < cfg.power.t3_threshold < 1:
        errs.append("power.t3_threshold must be in (0.5, 1)")
    if cfg.power.holdout.train_pool not in ("total", "unrelated"):
        errs.append("power.holdout.train_pool must be total or unrelated")
    if cfg.kinship.method not in ("auto", "plink2", "king_numpy"):
        errs.append("kinship.method must be auto, plink2 or king_numpy")
    if cfg.spread.iterations < 100 or cfg.effect.iterations < 100:
        errs.append("iterations must be at least 100")
    seen = set()
    for s in cfg.labels:
        if s.name in seen:
            errs.append(f"labels: duplicate source name {s.name!r}")
        seen.add(s.name)
        if s.kind not in ("alphamissense", "clinvar", "proteingym", "mavedb", "table"):
            errs.append(f"labels.{s.name}: unknown kind {s.kind!r}")
        if s.damaging_rule not in ("class_label", "score_cutoff", "median", "quantile"):
            errs.append(f"labels.{s.name}: unknown damaging_rule {s.damaging_rule!r}")
    if errs:
        raise ConfigError("; ".join(errs))


def load(path: str | Path | None = None, overrides: dict[str, Any] | None = None) -> Config:
    """Load a config file over the built-in defaults. ``path=None`` gives the defaults alone."""
    warnings: list[str] = []
    raw: dict[str, Any] = {}
    base = Path.cwd()
    if path is not None:
        p = Path(path).expanduser()
        if not p.is_file():
            raise ConfigError(f"config file not found: {p}")
        with p.open("r", encoding="utf-8") as fh:
            raw = yaml.safe_load(fh) or {}
        if not isinstance(raw, dict):
            raise ConfigError(f"{p}: top level must be a mapping")
        base = p.resolve().parent
    raw = copy.deepcopy(raw)
    raw["labels"] = _merge_labels(_default_labels(), raw.get("labels"))
    cfg = _build(Config, raw, "config", warnings)
    _resolve_paths(cfg, base)
    # Command-line overrides apply after path resolution; a relative --out is relative to the
    # current directory, like any other command-line path.
    for k, v in (overrides or {}).items():
        if v is None:
            continue
        if k == "out_dir":
            v = str(Path(v).expanduser().resolve())
        setattr(cfg, k, v)
    for s in cfg.labels:
        if s.kind == "clinvar" and not s.eval_only:
            warnings.append(f"labels.{s.name}: ClinVar is evaluation-only by standing rule; eval_only forced to true")
            s.eval_only = True
    cfg.source_path = str(Path(path).resolve()) if path else None
    cfg.warnings = warnings
    validate(cfg)
    for w in warnings:
        print(f"[gvcal] config warning: {w}", file=sys.stderr)
    return cfg


def dump_yaml(cfg: Config) -> str:
    return yaml.safe_dump(cfg.to_dict(), sort_keys=False, default_flow_style=False)
