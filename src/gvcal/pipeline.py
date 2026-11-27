"""Stage runners: the I/O layer around the pure statistics modules.

Each stage reads what earlier stages wrote (when present), computes what it can, writes its
tables under ``<out>/<stage>/`` with a manifest, and records runtime decisions. A missing input
degrades a stage rather than failing the run (brief §0.2). The one exception is the ClinVar
guard, which always hard-fails.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

from . import census as census_mod
from . import gates as gates_mod
from . import guards
from . import kinship as kinship_mod
from . import power as power_mod
from . import report, spread
from .config import Config
from .io import bcftools, columns, panel as panel_io
from .io import labels as lab
from .provenance import Provenance
from .rng import stream

Log = Callable[[str], None]


def _log_default(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------------------------
# doctor
# --------------------------------------------------------------------------------------------


@dataclass
class Check:
    name: str
    status: str  # green | amber | red
    detail: str
    fix: str = ""


def _first_bcf(cfg: Config) -> str | None:
    for c in cfg.callset.chromosomes:
        b = cfg.bcf_for(c)
        if b and os.path.exists(b):
            return b
    return None


def doctor(cfg: Config, log: Log = _log_default) -> tuple[list[Check], int]:
    checks: list[Check] = []
    add = lambda *a: checks.append(Check(*a))  # noqa: E731

    add("config", "amber" if cfg.warnings else "green", f"{cfg.source_path or 'built-in defaults'} parsed" + (f"; {len(cfg.warnings)} warning(s): " + "; ".join(cfg.warnings) if cfg.warnings else ""), "fix the keys named in the warnings" if cfg.warnings else "")

    # output directory
    out_ok = True
    try:
        guards.check_output_dir(cfg)
        Path(cfg.out_dir).mkdir(parents=True, exist_ok=True)
        probe = Path(cfg.out_dir) / ".gvcal_write_probe"
        probe.write_text("ok")
        probe.unlink()
        eph = guards.ephemeral_prefix(cfg.out_dir, cfg.guards.ephemeral_prefixes)
        add("output dir", "amber" if eph else "green", f"{cfg.out_dir} writable" + (f"; EPHEMERAL ({eph}) allowed by config" if eph else "; persistent"), "move out_dir off the ephemeral disk" if eph else "")
    except guards.GuardError as e:
        out_ok = False
        add("output dir", "red", str(e), "set out_dir to a persistent path whose name contains none of the training patterns")
    except OSError as e:
        out_ok = False
        add("output dir", "red", f"{cfg.out_dir}: not writable ({e})", "create the directory or fix permissions")

    # tools
    exe = cfg.census.bcftools
    v = bcftools.version(exe)
    if v:
        vt = bcftools.version_tuple(exe)
        ft = bcftools.has_plugin("fill-tags", exe)
        add("bcftools", "green" if ft and vt >= (1, 10) else "red", f"{v} at {bcftools.find(exe)}; +fill-tags {'available' if ft else 'MISSING'}", "" if ft and vt >= (1, 10) else "install bcftools >= 1.10 with plugins (BCFTOOLS_PLUGINS)")
    else:
        add("bcftools", "red", f"{exe!r} not on PATH: census and kinship cannot run", "install bcftools (conda: bioconda::bcftools) or set census.bcftools")
    p2 = shutil.which(cfg.kinship.plink2)
    add("plink2", "green" if p2 else "amber", f"found at {p2}" if p2 else "not found: kinship uses the built-in KING-robust estimator", "")

    # BCFs
    bcf_samples: list[str] | None = None
    present = []
    if not cfg.callset.bcf:
        add("callset", "amber", "callset.bcf not set: census and kinship are skipped", "set callset.bcf (a path or a template with {chrom})")
    else:
        missing, noidx, old_idx = [], [], []
        for c in cfg.callset.chromosomes:
            b = cfg.bcf_for(c)
            if not b or not os.path.exists(b):
                missing.append(c)
                continue
            if not os.access(b, os.R_OK):
                missing.append(c + " (unreadable)")
                continue
            ix = bcftools.index_path(b)
            if not ix:
                noidx.append(c)
                continue
            if os.path.getmtime(ix) < os.path.getmtime(b):
                old_idx.append(c)
            present.append((c, b))
        st = "green" if present and not missing and not noidx else ("amber" if present else "red")
        detail = f"{len(present)}/{len(cfg.callset.chromosomes)} chromosome BCFs readable and indexed"
        if missing:
            detail += f"; missing: {', '.join(missing[:8])}"
        if noidx:
            detail += f"; no index: {', '.join(noidx[:8])}"
        add("callset", st, detail, "index with `bcftools index` (needs write access next to the BCF)" if noidx else ("check callset.bcf" if missing else ""))
        if present:
            tot = sum(os.path.getsize(b) for _, b in present)
            eph = [c for c, b in present if guards.ephemeral_prefix(b, cfg.guards.ephemeral_prefixes)]
            add("callset size", "amber" if eph else "green", f"{tot / 2**30:,.0f} GiB = {tot / 1e9:,.0f} GB over {len(present)} files (one dataset; GiB and GB are the same thing)"
                + (f"; READ FROM EPHEMERAL DISK for {', '.join(eph[:5])}" if eph else "; on persistent storage"), "point callset.bcf at the EBS copy (A-023)" if eph else "")
            dups = _find_duplicates(cfg, [b for _, b in present])
            if dups:
                add("callset duplicate", "amber", f"another copy exists at {dups[0]} (+{len(dups) - 1} more); the configured path is used (A-023)", "")
        if old_idx:
            add("callset index age", "amber", f"index older than data for {len(old_idx)} file(s) (e.g. {old_idx[0]}); bcftools warns but reads", "re-index if the BCFs were modified after indexing")
        if present and v:
            try:
                bcf_samples = bcftools.list_samples(present[0][1], exe)
                diff = []
                for c, b in present[1:]:
                    s = bcftools.list_samples(b, exe)
                    if s != bcf_samples:
                        diff.append(c)
                add("callset samples", "amber" if diff else "green", f"{len(bcf_samples):,} samples in {present[0][0]}" + (f"; sample lists differ in {', '.join(diff)}" if diff else "; identical across files"), "")
            except bcftools.BcftoolsError as e:
                add("callset samples", "red", str(e)[:300], "check the BCF")

    # panel
    if not cfg.panel.path:
        add("panel", "red", "panel.path not set: no populations, so census/kinship/power use illustrative inputs only", "set panel.path")
    elif not os.path.exists(cfg.panel.path):
        add("panel", "red", f"{cfg.panel.path} not found", "fix panel.path")
    else:
        try:
            pr = panel_io.resolve_panel(cfg, bcf_samples)
            add("panel columns", "green", pr.resolution.describe() + ("; " + "; ".join(pr.notes[1:]) if len(pr.notes) > 1 else ""), "")
            alt = ", ".join(f"{k}: {v}" for k, v in pr.alternative_counts.items())
            add("panel populations", "green", f"{pr.n_populations} populations, {pr.n_regions} regions, {len(pr.table):,} samples usable (team expects 78; source papers say 80. Alternatives: {alt or 'none'})", "")
            if pr.bcf_checked:
                st = "green" if not pr.panel_only and not pr.bcf_only else "amber"
                add("panel ∩ BCF", st, f"{len(pr.table):,} in both; {len(pr.panel_only)} panel-only (e.g. {pr.panel_only[:3]}); {len(pr.bcf_only)} BCF-only (e.g. {pr.bcf_only[:3]})", "orphans are excluded from every count" if st == "amber" else "")
                if len(pr.table) == 0:
                    checks[-1].status = "red"
                    checks[-1].fix = "sample IDs do not intersect: check the panel's sample column and ID format"
        except columns.ColumnResolutionError as e:
            add("panel columns", "red", str(e).replace("\n", " "), "name the columns in panel.columns")
        except (OSError, ValueError) as e:
            add("panel", "red", f"{type(e).__name__}: {e}", "check the panel file")

    # reference
    if not cfg.reference_fasta:
        add("reference", "amber", "reference_fasta not set: label REF alleles are not checked", "set reference_fasta (uncompressed FASTA + .fai)")
    elif not os.path.exists(cfg.reference_fasta) or not os.path.exists(cfg.reference_fasta + ".fai"):
        add("reference", "amber", f"{cfg.reference_fasta} or its .fai missing: REF check skipped", "index with `samtools faidx`")
    else:
        try:
            from .io.fasta import Fasta

            with Fasta(cfg.reference_fasta) as fa:
                cont = fa.contigs()
            prefixed = sum(c.startswith("chr") for c in cont)
            missing_c = [c for c in cfg.callset.chromosomes if c not in cont]
            add("reference", "amber" if missing_c else "green", f"{len(cont)} contigs ({prefixed} chr-prefixed)" + (f"; missing {missing_c[:5]}" if missing_c else ""), "")
        except (OSError, ValueError) as e:
            add("reference", "amber", str(e), "")

    # label sources
    for s in cfg.labels:
        nm = f"label: {s.name}" + (" (eval-only)" if s.eval_only or s.kind == "clinvar" else "")
        if not s.enabled:
            add(nm, "amber", "disabled", "")
            continue
        if not s.path:
            add(nm, "amber", "no path: source skipped (A-019)" + (f"; {s.note}" if s.note else ""), "" if s.note else f"set labels[{s.name}].path to use it")
            continue
        if cfg.excluded_by(s.path):
            add(nm, "amber", f"path belongs to excluded data {cfg.excluded_by(s.path).name!r}: not read (A-022)", "")
            continue
        if not os.path.exists(s.path):
            add(nm, "amber", f"{s.path} not found: skipped (A-019)", "fix the path")
            continue
        add(nm, *_probe_label(s))

    # excluded data (A-022): reported separately, never read
    for e in cfg.exclusions:
        used = [r for r, pth in cfg.input_paths().items() if cfg.excluded_by(pth) is e]
        where = ""
        if e.path and os.path.exists(e.path):
            where = f"present at {e.path}"
        add(f"excluded: {e.name}", "amber" if used else "green", f"{e.people} people; {e.reason}. " + (f"Config points at it ({', '.join(used)}): ignored. " if used else "Not referenced by the config. ") + where, "")

    # model scores
    if cfg.model_scores.base and cfg.model_scores.adapted:
        ok = all(os.path.exists(p) for p in (cfg.model_scores.base, cfg.model_scores.adapted))
        add("model scores", "green" if ok else "amber", "base and adapted score files present" if ok else "configured but missing", "")
    else:
        add("model scores", "amber", "not available yet: Gate B observed comparison is a labelled placeholder (A-020)", "set model_scores.base / .adapted when they exist")
    if cfg.power.holdout.existing:
        ex = os.path.exists(cfg.power.holdout.existing)
        add("existing held-out list", "green" if ex else "amber", cfg.power.holdout.existing + ("" if ex else " not found"), "")

    log_table(checks, log)
    # Exit non-zero only if nothing can run at all: everything writes to out_dir.
    return checks, (0 if out_ok else 1)


def _find_duplicates(cfg: Config, files: list[str], max_depth: int = 5) -> list[str]:
    """Same-named callset files under ``callset.duplicate_search_dirs`` (bounded walk)."""
    names = {os.path.basename(f) for f in files}
    found = []
    for root in cfg.callset.duplicate_search_dirs:
        if not os.path.isdir(root):
            continue
        base = root.rstrip("/").count("/")
        for d, subdirs, fs in os.walk(root):
            if d.count("/") - base >= max_depth:
                subdirs[:] = []
            for f in fs:
                if f in names and os.path.realpath(os.path.join(d, f)) not in {os.path.realpath(x) for x in files}:
                    found.append(os.path.join(d, f))
            if len(found) > 50:
                return sorted(found)
    return sorted(found)


def _probe_label(s) -> tuple[str, str, str]:
    try:
        if s.kind == "alphamissense":
            skip = lab._header_skip(s.path)
            with lab._open_text(s.path) as fh:
                for _ in range(skip):
                    fh.readline()
                head = fh.readline().rstrip("\n").split("\t")
            r = columns.resolve(head, columns.ALPHAMISSENSE_COLUMNS, s.columns, required={"chrom", "pos", "ref", "alt"}, source=s.name)
            return "green", f"columns resolve ({r.describe()})", ""
        if s.kind == "clinvar":
            with lab._open_text(s.path) as fh:
                fd = next((ln for ln in fh if ln.startswith("##fileDate")), "")
            return "green", f"VCF readable{' · ' + fd.strip() if fd else ''}; evaluation-only guard active", ""
        if s.kind == "proteingym":
            import zipfile

            with zipfile.ZipFile(s.path) as z:
                n = sum(1 for x in z.namelist() if x.endswith(".csv"))
            if not s.uniprot_map:
                return "amber", f"zip with {n} assay CSVs, protein-level only; no uniprot_map, so it cannot be placed on GRCh38: skipped", "provide labels.proteingym.uniprot_map (entry name -> accession TSV)"
            return "green", f"zip with {n} assay CSVs; uniprot_map set", ""
        if s.kind == "mavedb":
            try:
                lab.check_mavedb(s)
            except lab.SkipSource as e:
                return "amber", str(e), "provide a variant-level table (kind: table)"
        if s.kind == "table":
            with lab._open_text(s.path) as fh:
                head = fh.readline().rstrip("\n")
            sep = "," if s.path.endswith((".csv", ".csv.gz")) else "\t"
            columns.resolve(head.split(sep), columns.TABLE_LABEL_COLUMNS, s.columns, required={"chrom", "pos", "ref", "alt"}, source=s.name)
            return "green", "columns resolve", ""
        return "green", "present", ""
    except columns.ColumnResolutionError as e:
        return "red", str(e).replace("\n", " "), f"name the columns in labels[{s.name}].columns"
    except Exception as e:  # noqa: BLE001 - doctor reports, never crashes
        return "red", f"{type(e).__name__}: {e}", "check the file"


def log_table(checks: list[Check], log: Log) -> None:
    colour = sys.stderr.isatty()
    mark = {"green": ("\033[32m", "GREEN"), "amber": ("\033[33m", "AMBER"), "red": ("\033[31m", "RED  ")}
    w = max(len(c.name) for c in checks)
    for c in checks:
        code, txt = mark[c.status]
        label = f"{code}{txt}\033[0m" if colour else txt
        log(f"  {label}  {c.name:<{w}}  {c.detail}" + (f"\n  {'':5}  {'':<{w}}  fix: {c.fix}" if c.fix and c.status != "green" else ""))
    n = {s: sum(c.status == s for c in checks) for s in ("green", "amber", "red")}
    log(f"doctor: {n['green']} green, {n['amber']} amber, {n['red']} red")


# --------------------------------------------------------------------------------------------
# panel
# --------------------------------------------------------------------------------------------


def get_panel(cfg: Config, log: Log = _log_default) -> pd.DataFrame | None:
    """The resolved panel: from ``gvcal panel`` output if present, else resolved now (not written)."""
    tbl = panel_io.load_resolved(cfg.out_dir)
    if tbl is not None:
        return tbl
    if not cfg.panel.path or not os.path.exists(cfg.panel.path):
        return None
    b = _first_bcf(cfg)
    samples = bcftools.list_samples(b, cfg.census.bcftools) if b and bcftools.find(cfg.census.bcftools) else None
    return panel_io.resolve_panel(cfg, samples).table


def run_panel(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    if not cfg.panel.path or not os.path.exists(cfg.panel.path):
        log(f"panel: panel.path not set or missing ({cfg.panel.path}); skipped")
        return 0
    prov = Provenance(cfg, "panel")
    prov.add_input("panel", cfg.panel.path)
    prov.add_input("panel_keep_list", cfg.panel.keep_list)
    b = _first_bcf(cfg)
    samples = None
    if b and bcftools.find(cfg.census.bcftools):
        prov.add_input("bcf_for_samples", b)
        samples = bcftools.list_samples(b, cfg.census.bcftools)
    pr = panel_io.resolve_panel(cfg, samples)
    log(f"panel: {pr.n_populations} populations, {pr.n_regions} regions, {len(pr.table):,} samples")
    for n in pr.notes:
        log(f"  {n}")
    if dry_run:
        return 0
    guards.check_output_dir(cfg)
    d = report.stage_dir(cfg, "panel")
    path = d / "panel_resolved.tsv"
    report.write_text(cfg, path, "".join(f"# {h}\n" for h in prov.header_lines()) + pr.table.to_csv(sep="\t", index=False, lineterminator="\n"))
    pops = pr.table.groupby(["region", "population"]).size().rename("n_samples").reset_index()
    regions = pr.table.groupby("region").agg(n_samples=("sample_id", "size"), n_populations=("population", "nunique")).reset_index()
    alt = pd.DataFrame(
        [{"label_column": pr.resolution.mapping["population"], "n_populations": pr.n_populations, "used": True}]
        + [{"label_column": k, "n_populations": v, "used": False} for k, v in pr.alternative_counts.items() if k != pr.resolution.mapping["population"]]
    )
    orphans = pd.DataFrame([{"sample_id": s, "found_in": "panel only"} for s in pr.panel_only] + [{"sample_id": s, "found_in": "BCF only"} for s in pr.bcf_only])
    summary = (
        f"**The panel resolves to {pr.n_populations} populations** in {pr.n_regions} regions, {len(pr.table):,} samples "
        f"(A-003: the team expects 78; source papers say 80). {pr.n_rows_in_file:,} rows in the file; "
        f"{pr.n_missing_population} without a population; {pr.n_not_in_keep_list} not in the keep list; "
        f"{len(pr.panel_only)} panel-only and {len(pr.bcf_only)} BCF-only samples excluded. Columns: {pr.resolution.describe()}."
    )
    outs = report.write_table(cfg, prov, pops, "population_summary", "Samples per population", summary)
    outs += report.write_table(cfg, prov, regions, "region_summary", "Samples per region", summary)
    outs += report.write_table(cfg, prov, alt, "alternative_labels", "Population count by label column", "The 78-versus-80 question (A-003): how many populations each candidate label column gives over the same samples.")
    exc = pd.DataFrame(
        [
            {
                "dataset": e.name,
                "people": e.people,
                "reason": e.reason,
                "referenced_by_config": ", ".join(r for r, pth in cfg.input_paths().items() if cfg.excluded_by(pth) is e),
                "known_path": e.path or "",
                "present": bool(e.path and os.path.exists(e.path)),
                "in_census": False,
            }
            for e in cfg.exclusions
        ]
    )
    outs += report.write_table(cfg, prov, exc, "excluded_cohorts", "Data excluded from the census (reported separately)", "Recently acquired data kept out of the corpus and of every count here, so results stay comparable with the training corpus (A-022). Listed only; never read.")
    outs += report.write_table(cfg, prov, orphans, "orphans", "Samples in only one of panel and BCF", "Excluded from every count.")
    decisions = [{"id": "RT-panel-columns", "confidence": "medium" if any("fallback" in h for h in pr.resolution.how.values()) else "high", "decision": f"panel columns: {pr.resolution.describe()}", "detail": "; ".join(pr.notes)}]
    report.write_decisions(cfg, "panel", decisions)
    prov.notes += pr.notes
    prov.write_manifest(d, [str(p) for p in outs] + [str(path)])
    return 0


# --------------------------------------------------------------------------------------------
# labels
# --------------------------------------------------------------------------------------------


def build_labels(cfg: Config, log: Log = _log_default) -> list[lab.SourceStatus]:
    sts = []
    for s in cfg.labels:
        st = lab.build_source(cfg, s, cfg.callset.chromosomes)
        log(f"labels: {s.name}: {st.status} - {st.message} ({st.rows_kept:,} rows kept)")
        sts.append(st)
    return sts


def write_label_tables(cfg: Config, statuses: list[lab.SourceStatus], counts: pd.DataFrame | None) -> None:
    prov = Provenance(cfg, "labels")
    for s in cfg.labels:
        if s.enabled and s.path:
            prov.add_input(f"label:{s.name}", s.path)
    prov.add_input("reference_fasta", cfg.reference_fasta)
    rows = pd.DataFrame([st.row() for st in statuses])
    outs = report.write_table(
        cfg, prov, rows, "label_sources", "Label sources", "One row per configured label source. Red = dropped, amber = skipped (missing or unusable), green = used. ClinVar is evaluation-only.", lineage={s.name for s in statuses}
    )
    if counts is not None and not counts.empty:
        ov = counts[counts["source"] != "all"].pivot_table(index=["region", "name", "af_bin"], columns="source", values="n_variants", aggfunc="sum").reset_index()
        ov = ov.rename(columns={"name": "population"})
        outs += report.write_table(cfg, prov, ov, "overlap_by_population", "Labelled variants observed per population", "Variants observed (AC ≥ 1) in each population that carry a label from each source, per allele-frequency bin. A zero column means a silent join failure was caught (see label_repairs).", lineage=set(counts["source"]) - {"all"})
    decisions = []
    for st in statuses:
        if st.status == "red":
            decisions.append({"id": f"RT-labels-{st.name}-dropped", "confidence": "low", "decision": f"label source {st.name} dropped", "detail": st.message})
        elif st.status == "amber":
            decisions.append({"id": f"RT-labels-{st.name}-skipped", "confidence": "medium", "decision": f"label source {st.name} skipped", "detail": st.message})
    report.write_decisions(cfg, "labels", decisions)
    prov.write_manifest(report.stage_dir(cfg, "labels"), [str(p) for p in outs])


def run_labels(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    if dry_run:
        for s in cfg.labels:
            log(f"labels (dry run): {s.name} [{s.kind}] path={s.path} enabled={s.enabled}")
        return 0
    guards.check_output_dir(cfg)
    sts = build_labels(cfg, log)
    counts = None
    p = report.stage_dir(cfg, "census") / "census_counts.csv"
    if p.is_file():
        counts = report.read_table(p)
    write_label_tables(cfg, sts, counts)
    return 0


# --------------------------------------------------------------------------------------------
# census
# --------------------------------------------------------------------------------------------


def run_census(cfg: Config, region: str | None, workers: int | None, log: Log = _log_default, dry_run: bool = False) -> int:
    if not cfg.callset.bcf:
        log("census: callset.bcf not set; skipped (A-019)")
        return 0
    if not bcftools.find(cfg.census.bcftools):
        log("census: bcftools not found; skipped")
        return 0
    panel = get_panel(cfg, log)
    if panel is None or panel.empty:
        log("census: no panel; skipped")
        return 0
    if not dry_run:
        guards.check_output_dir(cfg)
    statuses = build_labels(cfg, log) if not dry_run else []
    res = census_mod.run(cfg, panel, statuses, region, workers, dry_run=dry_run, log=log)
    for n in res["notes"]:
        log(f"  note: {n}")
    if dry_run:
        return 0
    agg = census_mod.aggregate(cfg, res, statuses)
    prov = Provenance(cfg, "census")
    prov.add_input("panel", cfg.panel.path)
    for c in sorted({c.chrom for c in res["chunks"]}):
        prov.add_input(f"bcf:{c}", cfg.bcf_for(c))
    for s in lab.usable(statuses):
        prov.add_input(f"label:{s.name}", s.path)
    prov.add_upstream("panel_resolved", report.stage_dir(cfg, "panel") / "panel_resolved.tsv")
    lineage = {s.name for s in lab.usable(statuses)}
    covered = sorted({c.chrom for c in agg["chunks"]})
    desc = (
        f"Coverage: {len(agg['chunks'])} of {len(res['chunks'])} planned chunks done, chromosomes {', '.join(covered) or 'none'} "
        f"(region argument: {region or 'all configured'}). Allele frequency = {cfg.census.af_source} "
        f"({'panel-wide AC/AN over all panel samples' if cfg.census.af_source == 'global' else 'within each population'}, A-065). "
        "Observed = alternate allele count ≥ 1 in that population. source = all: every observed variant; otherwise only variants "
        "with a label from that source; n_damaging uses the source's damaging rule (A-005)."
    )
    outs = []
    if not agg["counts"].empty:
        agg["counts"]["af_source"] = cfg.census.af_label
        agg["region_counts"]["af_source"] = cfg.census.af_label
        outs += report.write_table(cfg, prov, agg["counts"], "census_counts", "Census: variants per population × frequency bin", desc, lineage)
        outs += report.write_table(cfg, prov, agg["region_counts"], "census_region_counts", "Census: variants per region × frequency bin", desc + " A variant counts once per region if observed in any of its populations.", lineage)
    chunks = pd.DataFrame(
        [
            {**{k: v for k, v in i["chunk"].items() if k != "bcf"}, "records": i["records"], "labelled_variants": i["labelled_variants"]}
            for i in sorted(res["infos"], key=lambda x: (x["chunk"]["chrom"], x["chunk"]["start"]))
        ]
    )
    # timings are not deterministic, so they go to the manifest, not the table (A-047)
    prov.notes.append("chunk seconds: " + json.dumps({f"{i['chunk']['chrom']}:{i['chunk']['start']}-{i['chunk']['end']}": i["seconds"] for i in res["infos"]}, sort_keys=True))
    outs += report.write_table(cfg, prov, chunks, "census_regions", "Census chunks", f"Cache: {res['dir']}. Per-chunk run times are in manifest.json." + (" Notes: " + "; ".join(res["notes"]) if res["notes"] else ""))
    if not agg["repairs"].empty:
        outs += report.write_table(cfg, prov, agg["repairs"], "label_repairs", "Label join: matches per key transform", "Callset variants matching each label source under each key transform (§6.4). 'chosen' is the transform used; 'exact' unless the exact join found nothing.", lineage)
    census_mod.save_analysis(cfg, agg["analysis"], res["signature"])
    report.write_decisions(cfg, "census", agg["decisions"] + [{"id": "RT-census-coverage", "confidence": "high" if region is None else "medium", "decision": f"census covers {', '.join(covered) or 'nothing'}", "detail": "partial-genome counts scale every floor; run without --region for the genome-wide numbers" if region else ""}])
    prov.notes += res["notes"]
    prov.write_manifest(report.stage_dir(cfg, "census"), [str(p) for p in outs])
    write_label_tables(cfg, statuses, agg["counts"])
    log(f"census: done; tables in {report.stage_dir(cfg, 'census')}")
    return 0


def load_counts(cfg: Config) -> pd.DataFrame | None:
    p = report.stage_dir(cfg, "census") / "census_counts.csv"
    return report.read_table(p) if p.is_file() else None


def load_region_counts(cfg: Config) -> pd.DataFrame | None:
    p = report.stage_dir(cfg, "census") / "census_region_counts.csv"
    return report.read_table(p) if p.is_file() else None


# --------------------------------------------------------------------------------------------
# kinship
# --------------------------------------------------------------------------------------------


def run_kinship(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    panel = get_panel(cfg, log)
    if panel is None or panel.empty:
        log("kinship: no panel; skipped")
        return 0
    if not cfg.callset.bcf or not bcftools.find(cfg.census.bcftools):
        log("kinship: no callset or bcftools; skipped")
        return 0
    if dry_run:
        log(f"kinship (dry run): regions {cfg.kinship.regions}, cutoff {cfg.kinship.cutoff}, method {cfg.kinship.method}")
        return 0
    guards.check_output_dir(cfg)
    prov = Provenance(cfg, "kinship")
    for r in cfg.kinship.regions:
        prov.add_input(f"bcf:{r}", cfg.bcf_for(r.split(':')[0]))
    prov.add_upstream("panel_resolved", report.stage_dir(cfg, "panel") / "panel_resolved.tsv")
    res = kinship_mod.run(cfg, panel, log)
    flagged = res.summary[res.summary["unrelated_set_near_empty"]]
    desc = (
        f"Method: {res.method} on {res.n_snps:,} thinned common SNVs from {', '.join(cfg.kinship.regions)} (A-042). Related = KING kinship ≥ "
        f"{cfg.kinship.cutoff} (third degree, A-008), within population. Unrelated set: greedy maximal independent set, a heuristic that is "
        f"maximal but not guaranteed maximum (A-009). **{int(res.summary['unrelated_set_empty'].sum())} population(s) have an empty unrelated set; "
        f"{len(flagged)} have ≤ {cfg.kinship.near_empty_max} unrelated people{': ' + ', '.join(flagged['population']) if len(flagged) else ''}.**"
        + (" Notes: " + "; ".join(res.notes) if res.notes else "")
    )
    outs = report.write_table(cfg, prov, res.summary, "kinship_summary", "Relatedness and unrelated sets per population", desc)
    outs += report.write_table(cfg, prov, res.pairs, "related_pairs", "Related pairs", desc, max_md_rows=100)
    path = report.stage_dir(cfg, "kinship") / "unrelated_membership.tsv"
    report.write_text(cfg, path, "".join(f"# {h}\n" for h in prov.header_lines()) + res.membership.to_csv(sep="\t", index=False, lineterminator="\n"))
    report.write_decisions(cfg, "kinship", [{"id": "RT-kinship-method", "confidence": "medium", "decision": f"kinship by {res.method}, {res.n_snps:,} SNVs", "detail": "; ".join(res.notes)}])
    prov.write_manifest(report.stage_dir(cfg, "kinship"), [str(p) for p in outs] + [str(path)])
    log(f"kinship: {len(res.pairs)} related pairs; {len(flagged)} population(s) near-empty")
    return 0


# --------------------------------------------------------------------------------------------
# spread
# --------------------------------------------------------------------------------------------


def _counts_for(counts: pd.DataFrame, source: str, af_bin: str) -> tuple[dict[str, int], dict[str, int], str]:
    sub = counts[(counts["source"] == source) & (counts["af_bin"] == af_bin)]
    n = {r.name: int(r.n_variants) for r in sub.itertuples() if int(r.n_variants) > 0}
    d = {r.name: int(r.n_damaging) for r in sub.itertuples() if int(r.n_variants) > 0}
    rule = str(sub["damaging_rule"].iloc[0]) if len(sub) and "damaging_rule" in sub else ""
    return n, d, rule


def pooled_p(n: dict[str, int], d: dict[str, int], fallback: float) -> tuple[float, str]:
    tot = sum(n.values())
    if tot == 0:
        return fallback, f"fallback {fallback} (no labelled variants)"
    p = sum(d.values()) / tot
    if not 0 < p < 1:
        return fallback, f"fallback {fallback} (measured rate {p:.3f} is degenerate)"
    return p, f"measured {p:.4f} over {tot:,} population-variant observations (A-006)"


def _null_rows(cfg: Config, label: str, n: dict[str, int], p: float, key: str, extra: dict) -> list[dict]:
    rows = []
    if len(n) < 2:
        return rows
    for w in (False, True):
        s = spread.null_summary(label, list(n.values()), p, cfg.spread.iterations, stream(cfg.seed, "null", key, label, w), weighted=w)
        rows.append({**extra, **s.row()})
    return rows


def run_spread(cfg: Config, iterations: int | None, log: Log = _log_default, dry_run: bool = False) -> int:
    if iterations:
        cfg.spread.iterations = iterations
        cfg.effect.iterations = iterations
    if dry_run:
        log(f"spread (dry run): {cfg.spread.iterations:,} iterations; primary statistic {cfg.spread.primary_statistic}")
        return 0
    guards.check_output_dir(cfg)
    prov = Provenance(cfg, "spread")
    counts = load_counts(cfg)
    rcounts = load_region_counts(cfg)
    prov.add_upstream("census_counts", report.stage_dir(cfg, "census") / "census_counts.csv")
    outs: list[Path] = []
    decisions: list[dict] = []
    B = cfg.spread.iterations
    p0 = cfg.spread.p_fallback

    # illustrative tables: need no data
    ill = []
    for k in cfg.spread.illustrative_k:
        for n in cfg.spread.illustrative_n:
            s = spread.null_summary(f"K={k}, n={n}", [n] * k, p0, B, stream(cfg.seed, "illustrative", k, n))
            ill.append(s.row())
    outs += report.write_table(cfg, prov, pd.DataFrame(ill), "illustrative_floor_grid", "Null spread for standard group counts and sizes (no data needed)", f"Equal n per group, p = {p0} (A-006 fallback). Columns *_p95_pp are the noise floor (95th percentile); *_mean_pp is the null mean, the figure the earlier 14-group table quoted (VALIDATION.md).")
    infl = []
    base_k = 14
    for n in (500, 1000, 5000):
        ref = None
        for k in sorted(set([2, 7, 8, base_k, 26, 52, 78, 80] + cfg.spread.illustrative_k)):
            s = spread.null_summary(f"K={k}", [n] * k, p0, B, stream(cfg.seed, "inflation", k, n))
            if k == base_k:
                ref = s
            infl.append({"n_per_group": n, "k_groups": k, "max_min_mean_pp": s.values["max_min"]["mean"], "max_min_p95_pp": s.values["max_min"]["p95"], "sd_mean_pp": s.values["sd"]["mean"], "sd_p95_pp": s.values["sd"]["p95"], "iqr_mean_pp": s.values["iqr"]["mean"], "expected_range_d_k": spread.expected_range_sd(k)})
        for r in infl:
            if r["n_per_group"] == n and ref is not None:
                r["max_min_mean_ratio_vs_k14"] = r["max_min_mean_pp"] / ref.values["max_min"]["mean"]
                r["sd_mean_ratio_vs_k14"] = r["sd_mean_pp"] / ref.values["sd"]["mean"]
                r["d_k_ratio_vs_k14"] = r["expected_range_d_k"] / spread.expected_range_sd(base_k)
    outs += report.write_table(cfg, prov, pd.DataFrame(infl), "group_count_inflation", "Group-count inflation of the null spread", f"At fixed n per group, the null max−min grows with the number of groups K, as the expected range of K normals (d_78/d_14 = {spread.expected_range_sd(78) / spread.expected_range_sd(14):.3f}). sd does not grow with K. This is why A-001 (which statistic) matters most. p = {p0}.")

    null_rows, sweep_rows, obs_rows, curve_rows, mde_rows = [], [], [], [], []
    have_data = counts is not None and not counts.empty
    sources = sorted(set(counts["source"]) - {"all"}) if have_data else []
    if not have_data:
        decisions.append({"id": "RT-spread-nodata", "confidence": "medium", "decision": "no census counts: only illustrative tables, and min_effect for illustrative configurations", "detail": "run `gvcal census` first"})
    for src in sources:
        for b in cfg.census.af_bins:
            n, d, rule = _counts_for(counts, src, b.name)
            if len(n) < 2:
                continue
            p, how = pooled_p(n, d, p0)
            extra = {"source": src, "af_bin": b.name, "damaging_rule": rule, "p_rule": how}
            null_rows += _null_rows(cfg, "all populations", n, p, f"{src}/{b.name}", extra)
            big = spread.largest_k(n, cfg.spread.large_k)
            null_rows += _null_rows(cfg, f"largest {cfg.spread.large_k}", big, p, f"{src}/{b.name}", extra)
            if rcounts is not None:
                rsub = rcounts[(rcounts["source"] == src) & (rcounts["af_bin"] == b.name) & (rcounts["n_variants"] > 0) & (rcounts["name"] != "UNKNOWN")]
                rn = {r.name: int(r.n_variants) for r in rsub.itertuples()}
                rd = {r.name: int(r.n_damaging) for r in rsub.itertuples()}
                null_rows += _null_rows(cfg, "regions", rn, p, f"{src}/{b.name}", extra)
            else:
                rn, rd = {}, {}
            if b.name in (cfg.census.primary_bin, cfg.gates.gate_a_bin):
                cut = cfg.spread.cutoffs or spread.default_cutoffs(n.values())
                for r in spread.cutoff_sweep(n, p, cut, B, lambda lbl, s=src, bb=b.name: stream(cfg.seed, "sweep", s, bb, lbl)):
                    sweep_rows.append({"source": src, "af_bin": b.name, "p_pooled": p, **r})
            for label, nn, dd in (("all populations", n, d), (f"largest {cfg.spread.large_k}", spread.largest_k(n, cfg.spread.large_k), None), ("regions", rn, rd)):
                if len(nn) < 2:
                    continue
                dd = dd if dd is not None else {k: d[k] for k in nn}
                o = spread.observed_spread(list(nn.values()), [dd[k] for k in nn])
                nullv = spread.simulate_null(list(nn.values()), p, B, stream(cfg.seed, "obsnull", src, b.name, label))
                row = {"source": src, "af_bin": b.name, "grouping": label, "k_groups": len(nn), "n_labelled_total": sum(nn.values()), "damaging_rule": rule, **o}
                for st in spread.STATISTICS:
                    row[f"{st}_null_p95_pp"] = float(np.percentile(nullv[st], 95)) * spread.PP
                    row[f"{st}_null_mean_pp"] = float(nullv[st].mean()) * spread.PP
                    row[f"{st}_p_value"] = spread.empirical_p_value(o[f"{st}_pp"] / spread.PP, nullv[st])
                    row[f"{st}_excess_over_floor_pp"] = o[f"{st}_pp"] - row[f"{st}_null_p95_pp"]
                obs_rows.append(row)

    # §5.3 minimum detectable effect
    deltas = np.round(np.arange(cfg.effect.delta_min_pp, cfg.effect.delta_max_pp + 1e-9, cfg.effect.delta_step_pp), 6)
    configs: list[tuple[str, dict[str, int], float]] = []
    psrc = cfg.spread.primary_source
    if have_data and psrc in sources:
        n, d, _ = _counts_for(counts, psrc, cfg.census.primary_bin)
        if len(n) >= 2:
            p, _ = pooled_p(n, d, p0)
            configs.append((f"{psrc}/{cfg.census.primary_bin}/all populations", n, p))
            configs.append((f"{psrc}/{cfg.census.primary_bin}/largest {cfg.spread.large_k}", spread.largest_k(n, cfg.spread.large_k), p))
    if not configs:
        if have_data:
            decisions.append({"id": "RT-spread-mde-source", "confidence": "medium", "decision": f"primary source {psrc!r} has no counts in bin {cfg.census.primary_bin!r}; min_effect uses illustrative configurations", "detail": f"sources with counts: {sources}"})
        configs = [("illustrative K=78, n=1000", {f"g{i}": 1000 for i in range(78)}, p0), ("illustrative K=14, n=1000", {f"g{i}": 1000 for i in range(14)}, p0)]
    for label, n, p in configs:
        stats_to_run = [cfg.spread.primary_statistic] + (["sd"] if cfg.spread.primary_statistic != "sd" else [])
        for st in stats_to_run:
            rhos = cfg.effect.rho_calls if st == cfg.spread.primary_statistic else cfg.effect.rho_calls[:1]
            for rho in rhos:
                try:
                    pc = spread.power_curve(list(n.values()), p, cfg.effect.baseline_spread_pp, deltas, rho, cfg.effect.iterations, lambda lbl, l=label, s=st, r=rho: stream(cfg.seed, "mde", l, s, r, lbl), statistic=st, alpha=cfg.effect.alpha, target=cfg.effect.power_target)
                except ValueError as e:
                    decisions.append({"id": "RT-spread-mde-error", "confidence": "low", "decision": f"power curve for {label} failed", "detail": str(e)})
                    continue
                for r in pc.rows():
                    curve_rows.append({"configuration": label, **r})
                mde_rows.append({"configuration": label, "statistic": st, "rho_calls": rho, "baseline_spread_pp": cfg.effect.baseline_spread_pp, "min_effect_pp": pc.min_effect_pp, "min_effect_floor_criterion_pp": pc.min_effect_floor_pp, "criterion_paired_pp": pc.criterion_paired_pp, "criterion_floor_pp": pc.criterion_floor_pp, "power_target": cfg.effect.power_target, "k_populations": pc.k, "n_total": pc.n_total, "p_pooled": p, "iterations": pc.iterations, "primary": st == cfg.spread.primary_statistic and rho == cfg.effect.rho_calls[0]})

    lineage = set(sources)
    if null_rows:
        outs += report.write_table(cfg, prov, pd.DataFrame(null_rows), "null_configurations", "Null distribution of the spread (the noise floor)", f"For each label source × frequency bin: the spread of a perfectly unbiased model, given the real per-group labelled-variant counts, in three configurations (brief §5.2): all populations, the {cfg.spread.large_k} largest, and the regions. The **95th percentile (*_p95_pp) is the noise floor**. Weighted rows weight sd and iqr by group size; max−min has no weighted form (A-026). {B:,} iterations.", lineage)
    if sweep_rows:
        outs += report.write_table(cfg, prov, pd.DataFrame(sweep_rows), "cutoff_sweep", "Noise floor against a minimum labelled-variant cutoff", "Populations with fewer labelled variants than the cutoff are excluded; the floor is recomputed on the rest. Read across to find where the 'gate this population' versus 'report only' line removes most of the floor while keeping most populations.", lineage)
    if obs_rows:
        outs += report.write_table(cfg, prov, pd.DataFrame(obs_rows), "observed_spread", "Observed spread beside its null floor", "The spread actually observed for each label source's own damaging calls. p_value = Monte Carlo probability of a spread at least this large with no ancestry effect; excess_over_floor = observed − null p95.", lineage)
    outs += report.write_table(cfg, prov, pd.DataFrame(curve_rows), "power_curve", "Power to detect a spread reduction (Gate B, paired)", f"Simulated directly under the alternative (brief §5.3, A-030/A-031): base-model true spread {cfg.effect.baseline_spread_pp} pp (A-032); adapted model's rates shrunk toward the pooled rate by Δ; each variant's two calls correlated with phi = rho_calls. power_paired_criterion: the observed reduction exceeds the 95th percentile of the reduction under Δ = 0 (primary). power_floor_criterion: it exceeds the single-model null floor (the brief's literal wording; far stricter).", lineage)
    outs += report.write_table(cfg, prov, pd.DataFrame(mde_rows), "min_effect", "Minimum detectable spread reduction (min_effect_pp, item 3.3a)", f"Smallest Δ on the grid ({deltas[0]}–{deltas[-1]} pp, step {cfg.effect.delta_step_pp}) with power ≥ {cfg.effect.power_target}. NA = not reached on the grid. The row marked primary is the proposal.", lineage)
    report.write_decisions(cfg, "spread", decisions)
    prov.write_manifest(report.stage_dir(cfg, "spread"), [str(p) for p in outs])
    log(f"spread: done; tables in {report.stage_dir(cfg, 'spread')}")
    return 0


# --------------------------------------------------------------------------------------------
# power
# --------------------------------------------------------------------------------------------


def _populations(cfg: Config, log: Log) -> tuple[list[power_mod.Population], str]:
    panel = get_panel(cfg, log)
    if panel is None or panel.empty:
        return [], "no panel"
    kin = report.stage_dir(cfg, "kinship") / "kinship_summary.csv"
    unrel: dict[str, int] = {}
    how = "n_unrelated = n_total (kinship not run; upper bound)"
    if kin.is_file():
        k = report.read_table(kin)
        unrel = dict(zip(k["population"], k["n_unrelated"].astype(int)))
        how = "n_unrelated from gvcal kinship"
    pops = []
    for (region, pop), g in panel.groupby(["region", "population"], sort=True):
        pops.append(power_mod.Population(pop, region, len(g), int(unrel.get(pop, len(g)))))
    return pops, how


def _distinct_label_counts(cfg: Config, source: str, af_bin: str) -> tuple[int, int] | None:
    """(positives, negatives) over distinct labelled variants in a bin, from the census analysis set."""
    vp = report.stage_dir(cfg, "census") / "analysis" / f"{source}.variants.parquet"
    b = cfg.bin(af_bin)
    src = cfg.label(source)
    if not vp.is_file() or b is None or src is None:
        return None
    v = pd.read_parquet(vp, columns=["af", "cls", "score"])
    if cfg.census.af_source == "global":
        v = v[(v["af"] >= b.lo) & (v["af"] < b.hi)]
    labelled, damaging, _ = lab.damaging_calls(src, v["cls"], v["score"])
    return int(damaging.sum()), int((labelled & ~damaging).sum())


def run_power(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    pc = cfg.power
    if dry_run:
        log(f"power (dry run): T3 threshold {pc.t3_threshold}, margins {pc.margins}")
        return 0
    guards.check_output_dir(cfg)
    prov = Provenance(cfg, "power")
    prov.add_upstream("kinship_summary", report.stage_dir(cfg, "kinship") / "kinship_summary.csv")
    prov.add_upstream("census_counts", report.stage_dir(cfg, "census") / "census_counts.csv")
    prov.add_input("existing_holdout", pc.holdout.existing)
    outs: list[Path] = []
    decisions: list[dict] = []
    n_req = power_mod.min_n_for_threshold(pc.t3_threshold, pc.t3_confidence, pc.t3_two_sided)

    req = []
    for thr in np.round(np.arange(0.55, 0.701, 0.01), 2):
        req.append({"threshold": float(thr), "n_per_side_one_sided": power_mod.min_n_for_threshold(float(thr), pc.t3_confidence, False), "n_per_side_two_sided": power_mod.min_n_for_threshold(float(thr), pc.t3_confidence, True), "configured": bool(abs(thr - pc.t3_threshold) < 1e-9)})
    outs += report.write_table(cfg, prov, pd.DataFrame(req), "t3_requirement", "People needed per side for the membership test (T3)", f"Smallest n withheld (and n retained) with 0.5 + z·SE(n) below the threshold, SE from Hanley–McNeil at AUC 0.5 (brief §5.5). Configured: threshold {pc.t3_threshold}, {'two' if pc.t3_two_sided else 'one'}-sided {pc.t3_confidence:.0%} → **{n_req} per side**.")

    pops, how = _populations(cfg, log)
    if pops:
        rows = power_mod.holdout_table(pops, n_req, pc.holdout.fixed_fraction, pc.holdout.fixed_count, pc.holdout.train_pool, pc.tokens_per_population, pc.usable_genome_bases, pc.context_length, pc.context_length_sensitivity)
        n_pow = sum(1 for p in pops if p.n_unrelated >= 2 * n_req)
        desc = (
            f"**{n_pow} of {len(pops)} populations can power T3 on their own** (need ≥ {2 * n_req} unrelated people: {n_req} withheld + {n_req} retained). "
            f"{how}. Rules: fixed_fraction {pc.holdout.fixed_fraction}, fixed_count {pc.holdout.fixed_count}, power_based, hybrid (power where possible, else a share of the pooled stratum; A-039/A-040). "
            f"n_train_remaining = {pc.holdout.train_pool} − held out (A-041). repetition_factor = tokens_per_population ({pc.tokens_per_population:.3g}) / (n_train_remaining × {pc.usable_genome_bases:.4g} / context_length {pc.context_length:g}), the brief's formula; "
            f"the ctx column repeats it at the corpus's actual context length (A-011). genome_passes_per_haplotype = tokens / (people × bases × 2) (A-038)."
        )
        if "kinship not run" in how:
            decisions.append({"id": "RT-power-unrelated", "confidence": "low", "decision": "n_unrelated taken as n_total because kinship has not run", "detail": "t3_powered is then an upper bound; run `gvcal kinship`"})
        outs += report.write_table(cfg, prov, pd.DataFrame(rows), "holdout_by_population", "Held-out sizing per population", desc)
        strata = power_mod.pooling_strata(pops, n_req)
        outs += report.write_table(cfg, prov, pd.DataFrame(strata), "pooling_strata", "Pooling recommendation for under-powered populations", f"Under-powered populations grouped within region, smallest first, until each stratum has ≥ {2 * n_req} unrelated people. powered = false means the whole region's under-powered populations together still fall short. holdout_per_population splits the stratum's {n_req} held-out people across its populations by size, never more than half of any population.")
        if pc.holdout.existing and os.path.exists(pc.holdout.existing):
            ex = pd.read_csv(pc.holdout.existing, sep="\t", dtype=str, comment="#")
            r = columns.resolve(list(ex.columns), columns.HOLDOUT_COLUMNS, pc.holdout.existing_columns, source="existing held-out list")
            counts_h = ex.groupby(r.mapping["population"]).size().to_dict()
            assess = power_mod.existing_holdout_assessment(counts_h, pops, pc.t3_threshold, pc.t3_confidence, pc.t3_two_sided)
            n_pass = sum(1 for a in assess if a["t3_can_pass"])
            tot = int(sum(counts_h.values()))
            pooled_ub = float(power_mod.auc_upper_bound(tot, pc.t3_confidence, pc.t3_two_sided))
            outs += report.write_table(cfg, prov, pd.DataFrame(assess), "existing_holdout", "The held-out list already drawn: can T3 pass?", f"{pc.holdout.existing}: {tot} people in {len(counts_h)} populations. **T3 can pass in {n_pass} of {len(assess)} populations.** Pooled over everyone (n = {tot} per side), the null AUC upper bound would be {pooled_ub:.3f}. Retained side capped at the held-out n.")
    else:
        decisions.append({"id": "RT-power-nopanel", "confidence": "medium", "decision": "no panel: held-out tables skipped", "detail": ""})

    # §5.4 AUROC precision
    counts = load_counts(cfg)
    clin = [s.name for s in cfg.labels if s.kind == "clinvar"]
    groups: list[tuple[str, str, int, int]] = []
    if counts is not None and not counts.empty:
        for src in clin:
            for b in [cfg.census.primary_bin] + [x.name for x in cfg.census.af_bins if x.name != cfg.census.primary_bin]:
                sub = counts[(counts["source"] == src) & (counts["af_bin"] == b)]
                if sub.empty or sub["n_variants"].sum() == 0:
                    continue
                for r in sub.itertuples():
                    groups.append((f"{src}/{b}", r.name, int(r.n_damaging), int(r.n_variants - r.n_damaging)))
                break  # primary bin first; the first bin with data is used
    if not groups:
        decisions.append({"id": "RT-power-auroc-illustrative", "confidence": "medium", "decision": "no ClinVar census counts: AUROC precision shown for illustrative sizes", "detail": "positives = negatives in {100, 300, 1000, 3000, 10000}"})
        groups = [("illustrative", f"n_pos=n_neg={x}", x, x) for x in (100, 300, 1000, 3000, 10000)]
    prec, verdicts = [], []
    scopes: dict[str, list[tuple[str, int, int]]] = {}
    for scope, name, npos, nneg in groups:
        scopes.setdefault(scope, []).append((name, npos, nneg))
    for scope, items in scopes.items():
        pooled = (None, 0, 0)
        if scope != "illustrative":
            src_name, bin_name = scope.split("/", 1)
            distinct = _distinct_label_counts(cfg, src_name, bin_name)
            if distinct is not None:
                pooled = ("pooled (distinct variants)", *distinct)
            else:
                pooled = ("pooled (sum over populations; overcounts shared variants)", sum(i[1] for i in items), sum(i[2] for i in items))
        entries = items + ([pooled] if pooled[0] else [])
        for name, npos, nneg in entries:
            hm = float(power_mod.hanley_mcneil_se(pc.base_auroc, npos, nneg))
            row = {"scope": scope, "group": name, "n_positive": npos, "n_negative": nneg, "base_auroc": pc.base_auroc, "hanley_mcneil_se": hm, "ci95_half_width": 1.96 * hm if not np.isnan(hm) else np.nan, "unpaired_delta_se": np.sqrt(2) * hm if not np.isnan(hm) else np.nan}
            if npos >= 2 and nneg >= 2:
                sb, sa, y = power_mod.simulate_binormal_scores(npos, nneg, pc.base_auroc, pc.auroc_score_rho, stream(cfg.seed, "auroc-sim", scope, name))
                bs = power_mod.paired_bootstrap_auroc_delta(sb, sa, y, None, pc.auroc_bootstrap_iterations, stream(cfg.seed, "auroc-boot", scope, name))
                row["paired_delta_se"] = bs["delta_se"]
                row["paired_over_unpaired_se"] = bs["delta_se"] / row["unpaired_delta_se"] if row["unpaired_delta_se"] else np.nan
            else:
                row["paired_delta_se"] = np.nan
                row["paired_over_unpaired_se"] = np.nan
            prec.append(row)
            if name == (pooled[0] or name) or scope == "illustrative":
                for m in pc.margins:
                    if not np.isnan(row["paired_delta_se"]):
                        v = power_mod.margin_verdict(m, row["paired_delta_se"], npos, nneg)
                        verdicts.append({"scope": scope, "group": name, **v, "unpaired_se": row["unpaired_delta_se"], "resolvable_if_unpaired": bool(row["unpaired_delta_se"] <= v["se_needed"])})
    outs += report.write_table(cfg, prov, pd.DataFrame(prec), "auroc_precision", "AUROC precision: standalone versus paired", f"Standalone: Hanley–McNeil SE at AUROC {pc.base_auroc} for each group's ClinVar positives (P/LP) and negatives (B/LB) (brief §5.4a). Paired: SE of AUROC(adapted) − AUROC(base) by the paired bootstrap, on scores simulated under a binormal model with within-class score correlation {pc.auroc_score_rho} (A-034), {pc.auroc_bootstrap_iterations:,} resamples. The paired SE is the one to set the margin against; the unpaired SE (√2 × standalone) is what you would get by comparing two independent evaluations.", set(clin))
    outs += report.write_table(cfg, prov, pd.DataFrame(verdicts), "margin_verdicts", "Is each candidate accuracy margin resolvable?", "Resolvable = with true Δ = 0, the one-sided 97.5% lower bound on Δ clears −margin with 80% power: margin ≥ 2.80 × paired SE (A-035). resolvable_if_unpaired shows the conclusion you would wrongly reach from the unpaired SE.", set(clin))
    report.write_decisions(cfg, "power", decisions)
    prov.write_manifest(report.stage_dir(cfg, "power"), [str(p) for p in outs])
    log(f"power: done; {n_req} per side needed for T3")
    return 0


# --------------------------------------------------------------------------------------------
# gates
# --------------------------------------------------------------------------------------------


def _quantile_sensitivity(cfg: Config, source: str, af_bin: str, q: float) -> tuple[dict[str, int], dict[str, int]] | None:
    """Recompute per-population damaging counts with a quantile rule (the team's Gate A metric)."""
    d = report.stage_dir(cfg, "census") / "analysis"
    vp, mp = d / f"{source}.variants.parquet", d / f"{source}.members.parquet"
    panel = get_panel(cfg)
    if not vp.is_file() or not mp.is_file() or panel is None:
        return None
    v = pd.read_parquet(vp)
    m = pd.read_parquet(mp)
    b = cfg.bin(af_bin)
    v = v[(v["af"] >= b.lo) & (v["af"] < b.hi) & v["score"].notna()]
    if v.empty:
        return None
    thr = float(np.quantile(v["score"], q))
    v = v.assign(dmg=v["score"] >= thr)
    mm = m.merge(v[["vid", "dmg"]], on="vid")
    pops = sorted(panel["population"].unique())
    g = mm.groupby("pop").agg(n=("vid", "size"), d=("dmg", "sum"))
    n = {pops[int(i)]: int(r.n) for i, r in g.iterrows() if r.n > 0}
    dd = {pops[int(i)]: int(r.d) for i, r in g.iterrows() if r.n > 0}
    return n, dd


def run_gates(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    if dry_run:
        log("gates (dry run)")
        return 0
    guards.check_output_dir(cfg)
    prov = Provenance(cfg, "gates")
    for up in ("census/census_counts.csv", "spread/min_effect.csv", "power/margin_verdicts.csv"):
        prov.add_upstream(up, Path(cfg.out_dir) / up)
    counts, rcounts = load_counts(cfg), load_region_counts(cfg)
    B = cfg.spread.iterations
    st = cfg.spread.primary_statistic
    g = cfg.gates
    rows = []
    for pub in g.published:
        src = pub.label_source
        have = counts is not None and src and not counts[(counts["source"] == src) & (counts["af_bin"] == g.gate_a_bin)].empty
        if not have:
            rows.append(gates_mod.gate_a_row(pub.predictor, src, "—", 0, 0, 0, float("nan"), float("nan"), float("nan"), float("nan"), None, pub.published_spread_pp, g.floor_multiplier, g.floor_pp, st, note=f"not evaluable: no label source with scores for {pub.predictor} on disk" if not src else f"not evaluable: source {src!r} has no census counts in bin {g.gate_a_bin!r}"))
            continue
        variants = [("population", "class label (A-005)", _counts_for(counts, src, g.gate_a_bin)[:2])]
        if rcounts is not None:
            rs = rcounts[(rcounts["source"] == src) & (rcounts["af_bin"] == g.gate_a_bin) & (rcounts["n_variants"] > 0) & (rcounts["name"] != "UNKNOWN")]
            variants.append(("region", "class label (A-005)", ({r.name: int(r.n_variants) for r in rs.itertuples()}, {r.name: int(r.n_damaging) for r in rs.itertuples()})))
        qs = _quantile_sensitivity(cfg, src, g.gate_a_bin, 0.75)
        if qs:
            variants.append(("population", "top quartile of scores (team metric, A-029)", qs))
        for grouping, rule, (n, d) in variants:
            n = {k: v for k, v in n.items() if v > 0}
            if len(n) < 2:
                continue
            p, _ = pooled_p(n, d, cfg.spread.p_fallback)
            nullv = spread.simulate_null(list(n.values()), p, B, stream(cfg.seed, "gateA", pub.predictor, grouping, rule))
            obs = spread.observed_spread(list(n.values()), [d[k] for k in n])
            vals = list(n.values())
            rows.append(gates_mod.gate_a_row(pub.predictor, src, grouping, len(n), sum(vals), min(vals), float(np.median(vals)), p, float(np.percentile(nullv[st], 95)) * spread.PP, float(nullv[st].mean()) * spread.PP, obs[f"{st}_pp"], pub.published_spread_pp, g.floor_multiplier, g.floor_pp, st, note=f"damaging = {rule}; published value is over 14 gnomAD/MCPS/SG10K groups, not these {len(n)} {grouping}s"))
    for r in rows:
        r["af_source"] = cfg.census.af_label
        is_anchor = r["predictor"] == g.anchor_predictor and r["verdict"] != "not evaluable"
        r["prior_internal_anchor_pp"] = g.anchor_spread_pp if r["predictor"] == g.anchor_predictor else float("nan")
        r["distance_from_anchor_pp"] = (r["reproduced_spread_pp"] - g.anchor_spread_pp) if is_anchor else float("nan")
    desc = (
        f"Tolerance = max({g.floor_multiplier:g} × null_floor_95, {g.floor_pp:g} pp) (A-016), with the floor computed from that predictor's own labelled-variant counts per group in bin {g.gate_a_bin!r}. "
        f"pass = |reproduced − published| ≤ tolerance. Statistic: {st} (A-001). af_source = {cfg.census.af_label}: bins use the callset's own AF, while the published predictors' bins used gnomAD (A-021), so this is not a like-for-like bin definition. "
        f"Second validation target: a prior internal run reproduced {g.anchor_predictor} at {g.anchor_spread_pp} pp (distance_from_anchor_pp; VALIDATION.md §6).  The team's current provisional tolerance is ±0.5 pp (gate_a.yaml); compare it with the floors here. "
        "Predictors without scores on disk (BayesDel, ClinPred, MetaRNN come from dbNSFP, not present) are listed as not evaluable."
    )
    outs = report.write_table(cfg, prov, pd.DataFrame(rows), "gate_a_tolerance", "Gate A tolerance per published predictor", desc, {r["label_source"] for r in rows if r["label_source"]})

    mde = Path(cfg.out_dir) / "spread" / "min_effect.csv"
    mv = Path(cfg.out_dir) / "power" / "margin_verdicts.csv"
    me_rows = report.read_table(mde).to_dict("records") if mde.is_file() else []
    mv_rows = report.read_table(mv).to_dict("records") if mv.is_file() else []
    prim = [r for r in me_rows if str(r.get("primary")).lower() == "true"]
    gb = gates_mod.gate_b_rows(prim, mv_rows)
    if not gb:
        gb = [{"item": "3.3a/3.3b", "configuration": "", "proposal": "not available", "unit": "", "derivation": "run `gvcal spread` and `gvcal power` first"}]
    outs += report.write_table(cfg, prov, pd.DataFrame(gb), "gate_b_proposals", "Gate B proposals (items 3.3a and 3.3b)", "min_effect_pp: the smallest true spread reduction the paired design detects with the target power (from spread/min_effect, primary rows). accuracy_margin: whether each candidate AUROC margin is resolvable with the available ClinVar labels (from power/margin_verdicts).")
    outs += _gate_b_observed(cfg, prov)
    prov.write_manifest(report.stage_dir(cfg, "gates"), [str(p) for p in outs])
    log(f"gates: done; tables in {report.stage_dir(cfg, 'gates')}")
    return 0


def _gate_b_observed(cfg: Config, prov: Provenance) -> list[Path]:
    ms = cfg.model_scores
    if not (ms.base and ms.adapted and os.path.exists(ms.base) and os.path.exists(ms.adapted)):
        placeholder = pd.DataFrame([{"status": "PLACEHOLDER: model scores not available yet (A-020)", "expected_base_scores": ms.base or "<set model_scores.base: TSV/Parquet with chrom,pos,ref,alt,score>", "expected_adapted_scores": ms.adapted or "<set model_scores.adapted>", "what_it_will_compute": "paired bootstrap of spread(base) − spread(adapted) on the same variants per population; ΔAUROC on ClinVar"}])
        return report.write_table(cfg, prov, placeholder, "gate_b_observed", "Gate B observed comparison (placeholder)", "This table is a clearly labelled stub until per-variant scores from the base and adapted models exist. Nothing in it is a result.")
    prov.add_input("model_scores:base", ms.base)
    prov.add_input("model_scores:adapted", ms.adapted)

    def read_scores(path: str) -> pd.DataFrame:
        df = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep="\t" if not path.endswith(".csv") else ",", dtype={"chrom": str, "ref": str, "alt": str})
        r = columns.resolve(list(df.columns), columns.MODEL_SCORE_COLUMNS, ms.columns, source=path)
        out = pd.DataFrame({"chrom": df[r.mapping["chrom"]].map(lab.normalize_chrom), "pos": df[r.mapping["pos"]].astype(np.int64), "ref": df[r.mapping["ref"]].astype(str).str.upper(), "alt": df[r.mapping["alt"]].astype(str).str.upper(), "score": pd.to_numeric(df[r.mapping["score"]], errors="coerce")})
        return out.drop_duplicates(["chrom", "pos", "ref", "alt"])

    base = read_scores(ms.base).rename(columns={"score": "score_base"})
    adapt = read_scores(ms.adapted).rename(columns={"score": "score_adapt"})
    rows = []
    d = report.stage_dir(cfg, "census") / "analysis"
    panel = get_panel(cfg)
    pops = sorted(panel["population"].unique()) if panel is not None else []
    src = cfg.spread.primary_source
    vp, mp = d / f"{src}.variants.parquet", d / f"{src}.members.parquet"
    if vp.is_file() and mp.is_file():
        v = pd.read_parquet(vp)
        b = cfg.bin(cfg.census.primary_bin)
        v = v[(v["af"] >= b.lo) & (v["af"] < b.hi)]
        j = v.merge(base, on=["chrom", "pos", "ref", "alt"]).merge(adapt, on=["chrom", "pos", "ref", "alt"]).dropna(subset=["score_base", "score_adapt"])
        if not j.empty:
            sgn = 1.0 if ms.higher_is_damaging else -1.0
            if ms.call_rule == "quantile":
                thr = float(np.quantile(sgn * j["score_base"], ms.call_quantile))
            else:
                thr = sgn * float(ms.call_cutoff)
            j = j.assign(cb=sgn * j["score_base"] >= thr, ca=sgn * j["score_adapt"] >= thr)
            m = pd.read_parquet(mp).merge(j[["vid", "cb", "ca"]], on="vid")
            res = spread.paired_bootstrap_spread_reduction(m["pop"].to_numpy(), m["cb"].to_numpy(), m["ca"].to_numpy(), len(pops), cfg.effect.iterations, stream(cfg.seed, "gateB-observed"), cfg.spread.primary_statistic)
            rows.append({"comparison": f"spread reduction ({cfg.spread.primary_statistic}), {src}/{cfg.census.primary_bin}", **res, "call_rule": f"{ms.call_rule} {ms.call_quantile if ms.call_rule == 'quantile' else ms.call_cutoff} of base scores"})
    for clin in [s.name for s in cfg.labels if s.kind == "clinvar"]:
        vp = d / f"{clin}.variants.parquet"
        if not vp.is_file():
            continue
        v = pd.read_parquet(vp)
        j = v.merge(base, on=["chrom", "pos", "ref", "alt"]).merge(adapt, on=["chrom", "pos", "ref", "alt"]).dropna(subset=["score_base", "score_adapt"])
        src_cfg = cfg.label(clin)
        j = j[j["cls"].isin(src_cfg.damaging_classes + src_cfg.benign_classes)]
        if j.empty:
            continue
        y = j["cls"].isin(src_cfg.damaging_classes).to_numpy()
        sgn = 1.0 if ms.higher_is_damaging else -1.0
        bs = power_mod.paired_bootstrap_auroc_delta(sgn * j["score_base"].to_numpy(), sgn * j["score_adapt"].to_numpy(), y, None, cfg.power.auroc_bootstrap_iterations, stream(cfg.seed, "gateB-auroc"))
        rows.append({"comparison": f"ΔAUROC (adapted − base) on {clin}", "observed_reduction_pp": np.nan, **bs, "n_variants": int(len(j))})
    return report.write_table(cfg, prov, pd.DataFrame(rows), "gate_b_observed", "Gate B observed comparison", "Paired comparisons of the adapted and base models on the same variants.", {"clinvar", src})


# --------------------------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------------------------


def _headline(cfg: Config) -> list[str]:
    h = []
    od = Path(cfg.out_dir)

    def tbl(rel):
        p = od / rel
        return report.read_table(p) if p.is_file() else None

    alt = tbl("panel/alternative_labels.csv")
    if alt is not None and not alt.empty:
        used = alt[alt["used"].astype(str).str.lower() == "true"].iloc[0]
        others = ", ".join(f"{r.label_column} → {r.n_populations}" for r in alt[alt["used"].astype(str).str.lower() != "true"].itertuples())
        h.append(f"**Population count: {int(used.n_populations)}** (label column `{used.label_column}`; alternatives: {others or 'none'}).")
    infl = tbl("spread/group_count_inflation.csv")
    if infl is not None:
        r = infl[(infl["n_per_group"] == 1000) & (infl["k_groups"] == 78)]
        if len(r):
            r = r.iloc[0]
            h.append(f"Group-count inflation: at 1,000 labelled variants per group, the null max−min mean is {r.max_min_mean_pp:.2f} pp at K = 78, {r.max_min_mean_ratio_vs_k14:.2f}× the K = 14 value; sd changes {r.sd_mean_ratio_vs_k14:.2f}×.")
    nc = tbl("spread/null_configurations.csv")
    if nc is not None and not nc.empty:
        sub = nc[(nc["source"] == cfg.spread.primary_source) & (nc["af_bin"] == cfg.census.primary_bin) & (nc["weighted"].astype(str).str.lower() == "false")]
        for r in sub.itertuples():
            h.append(f"Noise floor ({r.source}, {r.af_bin}, {r.configuration}, K = {r.k_populations}, n from {r.n_min} to {r.n_max}): max−min p95 **{r.max_min_p95_pp:.2f} pp** (mean {r.max_min_mean_pp:.2f}); sd p95 {r.sd_p95_pp:.2f} pp.")
    me = tbl("spread/min_effect.csv")
    if me is not None and not me.empty:
        for r in me[me["primary"].astype(str).str.lower() == "true"].itertuples():
            val = "not reached on the grid" if pd.isna(r.min_effect_pp) else f"{r.min_effect_pp:.1f} pp"
            h.append(f"min_effect_pp ({r.configuration}, rho {r.rho_calls}): **{val}** at {r.power_target:.0%} power.")
    req = tbl("power/t3_requirement.csv")
    if req is not None:
        r = req[req["configured"].astype(str).str.lower() == "true"]
        if len(r):
            h.append(f"T3 membership test needs **{int(r.iloc[0].n_per_side_one_sided)} withheld + {int(r.iloc[0].n_per_side_one_sided)} retained** people per tested group (one-sided; two-sided {int(r.iloc[0].n_per_side_two_sided)}).")
    hb = tbl("power/holdout_by_population.csv")
    if hb is not None and not hb.empty:
        one = hb[hb["rule"] == "power_based"]
        h.append(f"**{int(one['t3_powered'].astype(str).str.lower().eq('true').sum())} of {len(one)} populations can power T3 on their own.** See power/pooling_strata for the pooled alternative.")
    ex = tbl("power/existing_holdout.csv")
    if ex is not None and not ex.empty:
        h.append(f"Existing held-out list: T3 can pass in {int(ex['t3_can_pass'].astype(str).str.lower().eq('true').sum())} of {len(ex)} populations.")
    kn = tbl("kinship/kinship_summary.csv")
    if kn is not None and not kn.empty:
        ne = kn[kn["unrelated_set_near_empty"].astype(str).str.lower() == "true"]
        h.append(f"Kinship: {int(kn['related_pairs'].sum())} related pairs; {len(ne)} population(s) with a (near-)empty unrelated set{': ' + ', '.join(ne['population']) if len(ne) else ''}.")
    mv = tbl("power/margin_verdicts.csv")
    if mv is not None and not mv.empty:
        for r in mv[mv["group"].astype(str).str.startswith("pooled") | (mv["scope"] == "illustrative")].head(6).itertuples():
            h.append(f"Margin: {r.verdict}.")
    ga = tbl("gates/gate_a_tolerance.csv")
    if ga is not None and not ga.empty:
        for r in ga.itertuples():
            if r.verdict != "not evaluable":
                h.append(f"Gate A {r.predictor} ({r.grouping}, {r.note.split(';')[0]}): reproduced {r.reproduced_spread_pp:.2f} pp vs published {r.published_spread_pp} pp; floor95 {r.null_floor_95_pp:.2f}, tolerance {r.tolerance_pp:.2f} → **{r.verdict}**.")
    return h or ["No stage outputs yet."]


def run_report(cfg: Config, log: Log = _log_default, dry_run: bool = False) -> int:
    if dry_run:
        log("report (dry run)")
        return 0
    guards.check_output_dir(cfg)
    prov = Provenance(cfg, "report")
    run = report.assemble(cfg, prov, _headline(cfg))
    log(f"report: {run / 'REPORT.md'}")
    print(str(run / "REPORT.md"))
    return 0
