"""``gvcal`` command line (brief §8)."""

from __future__ import annotations

import functools
import sys
from pathlib import Path

import click

from . import __version__
from . import config as config_mod
from . import guards, pipeline


def common(f):
    """Global flags accepted by every subcommand: --config --out --seed --verbose --dry-run."""

    @click.option("--config", "config_path", type=click.Path(dir_okay=False), default=None, help="YAML config (defaults are built in).")
    @click.option("--out", "out_dir", type=click.Path(file_okay=False), default=None, help="Output directory (overrides out_dir).")
    @click.option("--seed", type=int, default=None, help="RNG seed (overrides seed).")
    @click.option("--verbose", "-v", is_flag=True, help="More progress output.")
    @click.option("--dry-run", is_flag=True, help="Show what would run; write nothing.")
    @functools.wraps(f)
    def wrapper(config_path, out_dir, seed, verbose, dry_run, **kw):
        try:
            cfg = config_mod.load(config_path, {"out_dir": out_dir, "seed": seed})
        except config_mod.ConfigError as e:
            click.echo(f"gvcal: config error: {e}", err=True)
            sys.exit(2)
        try:
            rc = f(cfg=cfg, verbose=verbose, dry_run=dry_run, **kw)
        except guards.ClinVarGuardError as e:
            click.echo(f"gvcal: {e}", err=True)
            sys.exit(3)  # always a hard failure (§2.2)
        except guards.GuardError as e:
            click.echo(f"gvcal: {e}", err=True)
            sys.exit(4)
        sys.exit(rc or 0)

    return wrapper


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="gvcal")
def main():
    """Null distributions and power for ancestry-spread gates. CPU only; no network."""


@main.command()
@click.option("--out", "out_path", type=click.Path(dir_okay=False), default=None, help="Where to write VALIDATION.md (default: repository root).")
@click.option("--seed", type=int, default=20261127)
@click.option("--iterations", type=int, default=10_000)
@click.option("--config", "config_path", type=click.Path(dir_okay=False), default=None, help="Optional: also report the Gate A anchor from this run's gates output.")
def validate(out_path, seed, iterations, config_path):
    """Reproduce the published noise-floor table (§7.1). Needs no config and no data."""
    from . import validate as v

    out = Path(out_path) if out_path else Path(__file__).resolve().parents[2] / "VALIDATION.md"
    anchor_csv, apred, app = None, "AlphaMissense", 8.0
    if config_path:
        cfg = config_mod.load(config_path)
        anchor_csv = Path(cfg.out_dir) / "gates" / "gate_a_tolerance.csv"
        apred, app = cfg.gates.anchor_predictor, cfg.gates.anchor_spread_pp
    res = v.run(out, seed=seed, iterations=iterations, anchor_csv=anchor_csv, anchor_pp=app, anchor_predictor=apred)
    b = res["best_pinned"]
    w = res["joint_winner"]
    click.echo(f"validate: {res['verdict']}: published floor = null {w.summary} of {w.statistic}, K={w.k}, p=0.25 (joint fit, worst column {100 * w.max_abs_rel:.1f}%)")
    click.echo(f"  brief's direct test (max_min, K=14, p=0.247) within 2%: {res['direct_pass']}")
    click.echo(f"  with p free, {res['n_within_2pct_free']} candidate definitions fit within 2% (the table alone cannot identify the statistic)")
    click.echo(f"  best headline-only fit at p=0.25: {b.statistic}/{b.summary}/K={b.k} ({100 * b.max_abs_rel:.2f}%), rejected by the joint fit")
    click.echo(f"  group-count inflation d78/d14 = {res['inflation']:.3f}; T3 needs {res['min_n']} per side at 0.60")
    click.echo(f"  wrote {res['path']} in {res['seconds']:.1f}s")


@main.command()
@common
def doctor(cfg, verbose, dry_run):
    """Check the environment, inputs and output directory (green/amber/red)."""
    _, rc = pipeline.doctor(cfg)
    return rc


@main.command()
@common
def panel(cfg, verbose, dry_run):
    """Resolve sample -> population -> region and reconcile with the BCF."""
    return pipeline.run_panel(cfg, dry_run=dry_run)


@main.command()
@common
def labels(cfg, verbose, dry_run):
    """Harmonise label sources onto (chrom, pos, ref, alt) and report overlaps."""
    return pipeline.run_labels(cfg, dry_run=dry_run)


@main.command()
@common
@click.option("--region", default=None, help="Chromosome(s) or region(s), e.g. chr22 or chr22:1-20000000. Default: all configured.")
@click.option("--workers", type=int, default=None, help="Parallel bcftools workers (default census.workers).")
def census(cfg, verbose, dry_run, region, workers):
    """Count variants per population x allele-frequency bin (cached, resumable)."""
    return pipeline.run_census(cfg, region, workers, dry_run=dry_run)


@main.command()
@common
def kinship(cfg, verbose, dry_run):
    """KING-robust relatedness within each population -> unrelated sets."""
    return pipeline.run_kinship(cfg, dry_run=dry_run)


@main.command()
@common
@click.option("--iterations", type=int, default=None, help="Simulation iterations (default spread.iterations).")
def spread(cfg, verbose, dry_run, iterations):
    """Null distribution of the spread, cutoff sweep, power curve and min_effect_pp."""
    return pipeline.run_spread(cfg, iterations, dry_run=dry_run)


@main.command()
@common
def power(cfg, verbose, dry_run):
    """AUROC precision, margin verdicts, T3 sizing and held-out tables."""
    return pipeline.run_power(cfg, dry_run=dry_run)


@main.command()
@common
def gates(cfg, verbose, dry_run):
    """Gate A tolerance table and Gate B proposals."""
    return pipeline.run_gates(cfg, dry_run=dry_run)


@main.command()
@common
def report(cfg, verbose, dry_run):
    """Assemble everything written so far into a timestamped run directory."""
    return pipeline.run_report(cfg, dry_run=dry_run)


@main.command(name="all")
@common
@click.option("--region", default=None)
@click.option("--workers", type=int, default=None)
def run_all(cfg, verbose, dry_run, region, workers):
    """panel, census, kinship, spread, power, gates, report in order."""
    rc = 0
    rc |= pipeline.run_panel(cfg, dry_run=dry_run)
    rc |= pipeline.run_census(cfg, region, workers, dry_run=dry_run)
    rc |= pipeline.run_kinship(cfg, dry_run=dry_run)
    rc |= pipeline.run_spread(cfg, None, dry_run=dry_run)
    rc |= pipeline.run_power(cfg, dry_run=dry_run)
    rc |= pipeline.run_gates(cfg, dry_run=dry_run)
    rc |= pipeline.run_report(cfg, dry_run=dry_run)
    return rc


if __name__ == "__main__":
    main()
