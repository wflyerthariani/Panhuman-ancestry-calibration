"""The canonical sample → population → region table (brief §6.2)."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from ..config import Config
from . import columns


@dataclass
class PanelResult:
    table: pd.DataFrame  # sample_id, population, region (only samples usable for analysis)
    resolution: columns.Resolution
    n_rows_in_file: int
    n_missing_population: int
    n_not_in_keep_list: int
    panel_only: list[str]  # in the panel (and keep list) but not in the BCF
    bcf_only: list[str]  # in the BCF but not in the panel
    bcf_checked: bool
    alternative_counts: dict[str, int]  # alternative label column -> number of populations
    notes: list[str] = field(default_factory=list)

    @property
    def n_populations(self) -> int:
        return int(self.table["population"].nunique())

    @property
    def n_regions(self) -> int:
        return int(self.table["region"].nunique())


_MISSING = {"", "na", "nan", "none", "null", "."}


def _is_missing(s: pd.Series) -> pd.Series:
    return s.isna() | s.astype(str).str.strip().str.lower().isin(_MISSING)


def read_keep_list(path: str) -> list[str]:
    ids = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                ids.append(line.split()[0])
    return ids


def read_panel_file(path: str) -> pd.DataFrame:
    """Read a TSV (or CSV, by extension) panel as strings, without interpreting values."""
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, comment=None)


def resolve_panel(cfg: Config, bcf_samples: list[str] | None) -> PanelResult:
    raw = read_panel_file(cfg.panel.path)  # type: ignore[arg-type]
    res = columns.resolve(list(raw.columns), columns.PANEL_COLUMNS, cfg.panel.columns, source=f"panel {cfg.panel.path}")
    notes = [f"columns: {res.describe()}"]

    # A-046: a region column that is mostly empty is replaced by the next alias that is not,
    # unless the config named it explicitly. Recorded, never silent.
    if "region" not in cfg.panel.columns:
        chosen = res.mapping["region"]
        frac = float(_is_missing(raw[chosen]).mean())
        if frac > cfg.panel.max_region_missing_fraction:
            for alt in res.candidates["region"]:
                if alt != chosen and float(_is_missing(raw[alt]).mean()) <= cfg.panel.max_region_missing_fraction:
                    notes.append(
                        f"region column {chosen!r} is {frac:.0%} missing; used {alt!r} instead "
                        f"({float(_is_missing(raw[alt]).mean()):.0%} missing)"
                    )
                    res.mapping["region"], res.how["region"] = alt, f"fallback: {chosen!r} was {frac:.0%} missing"
                    break

    tbl = pd.DataFrame(
        {
            "sample_id": raw[res.mapping["sample_id"]].str.strip(),
            "population": raw[res.mapping["population"]].str.strip(),
            "region": raw[res.mapping["region"]].str.strip(),
        }
    )
    n_rows = len(tbl)
    if tbl["sample_id"].duplicated().any():
        dups = tbl.loc[tbl["sample_id"].duplicated(), "sample_id"].tolist()
        notes.append(f"{len(dups)} duplicated sample IDs; first occurrence kept (e.g. {dups[:3]})")
        tbl = tbl.drop_duplicates("sample_id", keep="first")
    miss_pop = _is_missing(tbl["population"])
    n_missing_pop = int(miss_pop.sum())
    tbl = tbl[~miss_pop].copy()
    tbl.loc[_is_missing(tbl["region"]), "region"] = "UNKNOWN"

    n_not_keep = 0
    if cfg.panel.keep_list:
        keep = set(read_keep_list(cfg.panel.keep_list))
        n_not_keep = int((~tbl["sample_id"].isin(keep)).sum())
        tbl = tbl[tbl["sample_id"].isin(keep)].copy()
        notes.append(f"keep list {cfg.panel.keep_list}: {len(keep)} IDs; {n_not_keep} panel samples not in it were dropped")

    panel_only: list[str] = []
    bcf_only: list[str] = []
    if bcf_samples is not None:
        in_bcf = set(bcf_samples)
        panel_only = sorted(set(tbl["sample_id"]) - in_bcf)
        bcf_only = sorted(in_bcf - set(tbl["sample_id"]))
        tbl = tbl[tbl["sample_id"].isin(in_bcf)].copy()

    alt_counts: dict[str, int] = {}
    for col in cfg.panel.alternative_population_columns:
        if col in raw.columns:
            sub = raw[raw[res.mapping["sample_id"]].str.strip().isin(set(tbl["sample_id"]))]
            vals = sub[col][~_is_missing(sub[col])]
            alt_counts[col] = int(vals.nunique())

    tbl = tbl.sort_values(["region", "population", "sample_id"], kind="stable").reset_index(drop=True)
    return PanelResult(
        table=tbl,
        resolution=res,
        n_rows_in_file=n_rows,
        n_missing_population=n_missing_pop,
        n_not_in_keep_list=n_not_keep,
        panel_only=panel_only,
        bcf_only=bcf_only,
        bcf_checked=bcf_samples is not None,
        alternative_counts=alt_counts,
        notes=notes,
    )


def load_resolved(out_dir: str | Path) -> pd.DataFrame | None:
    """The panel written by ``gvcal panel``, if present."""
    p = Path(out_dir) / "panel" / "panel_resolved.tsv"
    if not p.is_file():
        return None
    return pd.read_csv(p, sep="\t", dtype=str, comment="#", keep_default_na=False)
