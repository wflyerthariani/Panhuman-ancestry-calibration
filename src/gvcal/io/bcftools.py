"""A thin, tested wrapper around the ``bcftools`` binary.

BCF files are always read through bcftools, never parsed byte by byte (brief §3). Pipelines
are built as argument lists (no shell), run with ``Popen`` and streamed. Every process in a
pipeline is checked on exit, so a failure in the first stage is not hidden by a successful
last stage.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import IO, Iterator, Sequence


class BcftoolsError(RuntimeError):
    pass


def find(exe: str = "bcftools") -> str | None:
    if os.path.sep in exe:
        return exe if os.access(exe, os.X_OK) else None
    return shutil.which(exe)


def version(exe: str = "bcftools") -> str | None:
    path = find(exe)
    if not path:
        return None
    out = subprocess.run([path, "--version"], capture_output=True, text=True)
    first = (out.stdout or out.stderr).splitlines()
    return first[0].strip() if first else None


def version_tuple(exe: str = "bcftools") -> tuple[int, int]:
    v = version(exe) or ""
    m = re.search(r"(\d+)\.(\d+)", v)
    return (int(m.group(1)), int(m.group(2))) if m else (0, 0)


def index_path(bcf: str) -> str | None:
    for suffix in (".csi", ".tbi"):
        if Path(bcf + suffix).is_file():
            return bcf + suffix
    return None


def _run(args: Sequence[str]) -> str:
    out = subprocess.run(list(args), capture_output=True, text=True)
    if out.returncode != 0:
        raise BcftoolsError(f"{' '.join(args)} failed ({out.returncode}): {out.stderr.strip()[-2000:]}")
    return out.stdout


def list_samples(bcf: str, exe: str = "bcftools") -> list[str]:
    return [s for s in _run([exe, "query", "-l", bcf]).splitlines() if s]


def header(bcf: str, exe: str = "bcftools") -> str:
    return _run([exe, "view", "-h", bcf])


def contig_lengths(bcf: str, exe: str = "bcftools") -> dict[str, int]:
    """Contig lengths from the header; contigs without a length fall back to the index stats."""
    out: dict[str, int] = {}
    no_len = []
    for line in header(bcf, exe).splitlines():
        if line.startswith("##contig=<"):
            idm = re.search(r"ID=([^,>]+)", line)
            lm = re.search(r"length=(\d+)", line)
            if idm and lm:
                out[idm.group(1)] = int(lm.group(1))
            elif idm:
                no_len.append(idm.group(1))
    if no_len and index_path(bcf):
        # `bcftools index -s` prints contig, length ('.' when unknown), records
        try:
            for line in _run([exe, "index", "-s", bcf]).splitlines():
                parts = line.split("\t")
                if parts and parts[0] in no_len:
                    out[parts[0]] = int(parts[1]) if parts[1].isdigit() else 0
        except BcftoolsError:
            pass
    return out


def max_position(bcf: str, contig: str, exe: str = "bcftools") -> int:
    """Last record position on a contig (used when the header has no length). Reads the contig."""
    out = subprocess.run([exe, "query", "-r", contig, "-f", "%POS\n", bcf], capture_output=True, text=True)
    if out.returncode != 0:
        raise BcftoolsError(out.stderr.strip()[-500:])
    last = out.stdout.strip().rsplit("\n", 1)[-1]
    return int(last) if last.isdigit() else 0


def has_plugin(name: str, exe: str = "bcftools") -> bool:
    out = subprocess.run([exe, "plugin", "-l"], capture_output=True, text=True)
    return name in (out.stdout + out.stderr)


@contextmanager
def pipeline(commands: Sequence[Sequence[str]], nice: int = 0) -> Iterator[IO[bytes]]:
    """Run ``commands`` as a pipe; yield the last process's stdout (binary). Checks every exit code.

    Each process's stderr goes to an anonymous temporary file (not a pipe), so a chatty
    process cannot fill a pipe buffer and deadlock the pipeline.
    """
    procs: list[subprocess.Popen] = []
    errs: list[IO[bytes]] = []
    prev = None
    pre = ["nice", "-n", str(nice)] if nice and shutil.which("nice") else []
    try:
        for cmd in commands:
            err = tempfile.TemporaryFile()
            errs.append(err)
            p = subprocess.Popen(pre + list(cmd), stdin=prev, stdout=subprocess.PIPE, stderr=err)
            if prev is not None:
                prev.close()  # upstream gets SIGPIPE if downstream exits early
            prev = p.stdout
            procs.append(p)
        yield procs[-1].stdout  # type: ignore[misc]
    finally:
        if procs and procs[-1].stdout:
            procs[-1].stdout.close()
        failures = []
        for cmd, p, err in zip(commands, procs, errs):
            p.wait()
            err.seek(0)
            text = err.read().decode(errors="replace").strip()
            err.close()
            if p.returncode != 0:
                failures.append(f"{' '.join(cmd)} -> exit {p.returncode}: {text[-1500:]}")
        if failures:
            raise BcftoolsError("bcftools pipeline failed:\n" + "\n".join(failures))


def describe(commands: Sequence[Sequence[str]]) -> str:
    """The pipeline as a shell-like string, for --dry-run and logs."""
    return " | ".join(" ".join(_quote(a) for a in cmd) for cmd in commands)


def _quote(a: str) -> str:
    return a if re.fullmatch(r"[A-Za-z0-9_./:,=+@%-]+", a) else "'" + a.replace("'", "'\\''") + "'"


# --------------------------------------------------------------------------------------------
# command builders (pure, unit-tested)
# --------------------------------------------------------------------------------------------


def census_commands(
    exe: str,
    bcf: str,
    region: str,
    samples_file: str,
    groups_file: str,
    group_tags: Sequence[str],
) -> list[list[str]]:
    """One pass that counts every population at once.

    Equivalent to running the brief's per-population pipeline
    (``view -S <pop> | +fill-tags -t AC,AN,AF | query``) once per population. ``+fill-tags -S``
    computes AC_<group> and AN_<group> over exactly the same sample subsets, and the panel-wide
    AC/AN over all panel samples (ASSUMPTIONS.md A-024). A test checks the equivalence.
    """
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN"
    for tag in group_tags:
        fmt += f"\t%INFO/AC_{tag}\t%INFO/AN_{tag}"
    fmt += "\n"
    return [
        [exe, "view", "--no-version", "-Ou", "-S", samples_file, "--force-samples", "-r", region, bcf],
        [exe, "+fill-tags", "--no-version", "-Ou", "-", "--", "-S", groups_file, "-t", "AC,AN"],
        [exe, "query", "-f", fmt],
    ]


def per_population_commands(exe: str, bcf: str, region: str, pop_samples_file: str) -> list[list[str]]:
    """The brief's literal per-population pipeline (§6.3), used to cross-check the grouped pass."""
    return [
        [exe, "view", "--no-version", "-S", pop_samples_file, "--force-samples", "-r", region, bcf, "-Ou"],
        [exe, "+fill-tags", "--no-version", "-Ou", "-", "--", "-t", "AC,AN,AF"],
        [exe, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN\t%AF\n"],
    ]


def kinship_site_commands(exe: str, bcf: str, region: str, min_af: float) -> list[list[str]]:
    """Positions of common biallelic SNVs (uses INFO/AF, so genotypes are not decoded)."""
    expr = f'TYPE="snp" && N_ALT=1 && INFO/AF>={min_af} && INFO/AF<={1 - min_af}'
    return [[exe, "query", "-r", region, "-i", expr, "-f", "%CHROM\t%POS\t%REF\t%ALT\n", bcf]]


def kinship_genotype_commands(exe: str, bcf: str, region: str, targets_file: str, samples_file: str) -> list[list[str]]:
    return [
        [exe, "view", "--no-version", "-Ou", "-r", region, "-T", targets_file, "-S", samples_file, "--force-samples", "-v", "snps", "-m2", "-M2", bcf],
        [exe, "query", "-f", "%POS\t[%GT]\n"],
    ]
