"""Writing tables (CSV for machines, Markdown for people) and assembling the run report.

Every table goes through ``write_table``: guard checks, provenance header, deterministic
formatting and an atomic rename. ``assemble`` builds the timestamped run directory with the
final ``REPORT.md`` (brief §6.9).
"""

from __future__ import annotations

import datetime as _dt
import json
import math
import os
import re
import shutil
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from . import guards
from .config import Config
from .provenance import Provenance

STAGES = ("panel", "labels", "census", "kinship", "spread", "power", "gates")


def stage_dir(cfg: Config, stage: str) -> Path:
    return Path(cfg.out_dir) / stage


def cache_dir(cfg: Config, *parts: str) -> Path:
    return Path(cfg.out_dir, "cache", *parts)


# --------------------------------------------------------------------------------------------
# formatting
# --------------------------------------------------------------------------------------------


def _fmt(v: object) -> str:
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        f = float(v)
        if math.isnan(f):
            return "NA"
        if math.isinf(f):
            return "inf" if f > 0 else "-inf"
        if f == int(f) and abs(f) < 1e15:
            return str(int(f))
        return f"{f:.6g}"
    return str(v)


def _clean(df: pd.DataFrame) -> pd.DataFrame:
    return df.map(_fmt) if hasattr(df, "map") else df.applymap(_fmt)


def markdown_table(df: pd.DataFrame, max_rows: int = 200) -> str:
    if df.empty:
        return "_(no rows)_\n"
    shown = _clean(df.head(max_rows))
    cols = [str(c) for c in shown.columns]
    esc = lambda s: str(s).replace("|", "\\|").replace("\n", " ")  # noqa: E731
    out = ["| " + " | ".join(esc(c) for c in cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for row in shown.itertuples(index=False):
        out.append("| " + " | ".join(esc(v) for v in row) + " |")
    if len(df) > max_rows:
        out.append(f"\n_{len(df) - max_rows} more rows in the CSV._")
    return "\n".join(out) + "\n"


def _atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    os.replace(tmp, path)


def write_text(cfg: Config, path: Path, text: str, lineage: Iterable[str] = ()) -> Path:
    guards.check_write(path, cfg, lineage)
    _atomic_write(path, text)
    return path


def write_table(
    cfg: Config,
    prov: Provenance,
    df: pd.DataFrame,
    name: str,
    title: str,
    description: str,
    lineage: Iterable[str] = (),
    max_md_rows: int = 200,
) -> list[Path]:
    """Write ``<stage>/<name>.csv`` and ``<stage>/<name>.md`` with the provenance header.

    ``lineage``: label sources the table derives from. ClinVar in the lineage triggers the
    training-path guard (which also runs on every write as part of ``check_write``).
    """
    d = stage_dir(cfg, prov.stage)
    lineage = set(lineage)
    header = prov.header_lines() + [f"table: {name} — {title}"]
    if lineage:
        header.append("derived from label sources: " + ", ".join(sorted(lineage)))
    csv_path, md_path = d / f"{name}.csv", d / f"{name}.md"
    for p in (csv_path, md_path):
        guards.check_write(p, cfg, lineage)
    body = _clean(df).to_csv(index=False, lineterminator="\n") if not df.empty else ",".join(map(str, df.columns)) + "\n"
    _atomic_write(csv_path, "".join(f"# {h}\n" for h in header) + body)
    md = [f"# {title}", "", description.strip(), "", "<details><summary>Provenance</summary>", ""]
    md += [f"- {h}" for h in header]
    md += ["", "</details>", "", markdown_table(df, max_md_rows)]
    _atomic_write(md_path, "\n".join(md))
    return [csv_path, md_path]


def read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, comment="#", keep_default_na=True, na_values=["NA"])


def write_decisions(cfg: Config, stage: str, decisions: Sequence[dict]) -> Path:
    """Runtime decisions (repairs, fallbacks) made by a stage; the report lists the low ones first."""
    path = stage_dir(cfg, stage) / "decisions.json"
    return write_text(cfg, path, json.dumps(list(decisions), indent=2, sort_keys=True, default=str) + "\n", cfg.eval_only_sources())


def read_decisions(cfg: Config) -> list[dict]:
    out = []
    for stage in STAGES:
        p = stage_dir(cfg, stage) / "decisions.json"
        if p.is_file():
            for d in json.loads(p.read_text()):
                d.setdefault("stage", stage)
                out.append(d)
    return out


# --------------------------------------------------------------------------------------------
# final report
# --------------------------------------------------------------------------------------------

TABLE_GUIDE = {
    "panel/population_summary": "People per population after reconciling the panel with the BCF; the population count is the headline.",
    "panel/region_summary": "People and populations per region.",
    "panel/alternative_labels": "How many populations each candidate label column would give (78 vs 80).",
    "labels/label_sources": "Each label source: rows read, rows kept, class counts, chromosome naming, reference check, status.",
    "labels/overlap_by_population": "Labelled variants observed in each population, per source and frequency bin.",
    "census/census_counts": "Per population × frequency bin: all observed variants, and labelled / damaging counts per source.",
    "census/census_regions": "Which chromosome chunks the census covered, from cache or fresh.",
    "kinship/kinship_summary": "Per population: people, related pairs, size of the unrelated set, and whether it is (near-)empty.",
    "spread/null_configurations": "The noise floor: the spread a perfectly unbiased model would show, for all populations, the 26 largest, and the 7 regions.",
    "spread/cutoff_sweep": "How the noise floor falls as small populations are excluded; where to draw 'gate' versus 'report only'.",
    "spread/observed_spread": "The spread actually observed for each label source, beside its null floor and p-value.",
    "spread/group_count_inflation": "How the null max−min grows with the number of groups at fixed n (the headline 1.41×).",
    "spread/illustrative_floor_grid": "Null floor for standard group counts and sizes, needing no data.",
    "spread/power_curve": "Power to detect each true spread reduction Δ with the paired Gate B design.",
    "spread/min_effect": "The minimum detectable spread reduction (min_effect_pp) per configuration and call correlation.",
    "power/auroc_precision": "Standalone AUROC 95% CI half-width (Hanley–McNeil) against the paired-delta SE, per population and pooled.",
    "power/margin_verdicts": "For each candidate non-inferiority margin: resolvable or not, with the numbers.",
    "power/holdout_by_population": "Per population × held-out rule: people withheld, left to train on, repetition factor, and whether T3 can pass.",
    "power/pooling_strata": "Under-powered populations pooled within region until each stratum can power T3.",
    "power/t3_requirement": "People needed per side for the membership test to pass, as the threshold varies.",
    "power/existing_holdout": "The held-out list already drawn for the corpus: can T3 pass for each population?",
    "gates/gate_a_tolerance": "Gate A: per published predictor, the noise floor, the tolerance it implies, and pass/fail.",
    "gates/gate_b_proposals": "Gate B: proposed min_effect_pp and accuracy-margin guidance, with the inputs.",
    "gates/gate_b_observed": "Gate B observed comparison (placeholder until model scores exist).",
}


def _low_confidence_assumptions(repo_root: Path) -> list[tuple[str, str]]:
    path = repo_root / "ASSUMPTIONS.md"
    if not path.is_file():
        return []
    rows = []
    for line in path.read_text().splitlines():
        m = re.match(r"\|\s*\[?(A-\d{3})\]?(?:\([^)]*\))?\s*\|\s*(.+?)\s*\|\s*(low)\s*\|", line, re.I)
        if m:
            rows.append((m.group(1), m.group(2)))
    return rows


def _validation_headline(repo_root: Path) -> str:
    path = repo_root / "VALIDATION.md"
    if not path.is_file():
        return "VALIDATION.md not found: run `gvcal validate`."
    for line in path.read_text().splitlines():
        if line.startswith("**Verdict"):
            return line.strip("* ")
    return "See VALIDATION.md."


def assemble(cfg: Config, prov: Provenance, headline: list[str], now: _dt.datetime | None = None) -> Path:
    """Copy every stage's tables into ``runs/<UTC timestamp>/`` and write ``REPORT.md``."""
    now = now or _dt.datetime.now(_dt.timezone.utc)
    run = Path(cfg.out_dir) / "runs" / now.strftime("%Y%m%dT%H%M%SZ")
    repo_root = Path(__file__).resolve().parents[2]
    present, missing = [], []
    for stage in STAGES:
        d = stage_dir(cfg, stage)
        if not d.is_dir():
            missing.append(stage)
            continue
        for f in sorted(d.iterdir()):
            if f.suffix in (".csv", ".md", ".json") and not f.name.endswith(".tmp"):
                target = run / "tables" / stage / f.name
                guards.check_write(target, cfg, cfg.eval_only_sources())
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(f, target)
        present.append(stage)

    lows = _low_confidence_assumptions(repo_root)
    runtime = read_decisions(cfg)
    lines = [
        "# gvcal run report",
        "",
        f"Run directory `{run}`. Assembled from the stage outputs under `{cfg.out_dir}`.",
        "",
        "## Read this first",
        "",
        "Every unsupervised decision is logged in `ASSUMPTIONS.md`. The **low-confidence** ones "
        "below can each move headline numbers. Check them before quoting any number externally.",
        "",
    ]
    if lows:
        lines += [f"- **{i}**: {t}" for i, t in lows]
    else:
        lines.append("- (ASSUMPTIONS.md not found next to the toolkit; review it in the repository.)")
    low_rt = [d for d in runtime if str(d.get("confidence", "")).lower() == "low"]
    if low_rt:
        lines += ["", "Low-confidence decisions made at run time (repairs, fallbacks):", ""]
        lines += [f"- **{d.get('id', '?')}** ({d.get('stage')}): {d.get('decision')}. {d.get('detail', '')}" for d in low_rt]
    lines += ["", f"Validation (§7.1): {_validation_headline(repo_root)}", ""]
    if missing:
        lines += [f"Stages with no outputs yet: {', '.join(missing)}. Their tables are absent below.", ""]
    lines += ["## Headline numbers", ""] + [f"- {h}" for h in headline] + [""]
    lines += ["## Tables", "", "Each table is in `tables/<stage>/` as CSV (machine) and Markdown (human).", ""]
    for key, text in TABLE_GUIDE.items():
        stage, name = key.split("/")
        if (run / "tables" / stage / f"{name}.csv").is_file():
            lines.append(f"- [`{key}`](tables/{stage}/{name}.md): {text}")
    other = [d for d in runtime if str(d.get("confidence", "")).lower() != "low"]
    if other:
        lines += ["", "## Other run-time decisions", ""]
        lines += [f"- {d.get('id', '?')} ({d.get('stage')}, {d.get('confidence')}): {d.get('decision')}" for d in other]
    lines += ["", "## Provenance", ""] + [f"- {h}" for h in prov.header_lines()]
    write_text(cfg, run / "REPORT.md", "\n".join(lines) + "\n", cfg.eval_only_sources())
    prov.write_manifest(run, [str(p.relative_to(run)) for p in run.rglob("*") if p.is_file()])
    return run
