"""Provenance: what every output table was computed from (brief §2.6, §2.7).

Two records per stage:

- a **header** at the top of every CSV and Markdown table: the input paths with their sizes,
  mtimes and checksums, the config hash, the git commit, the RNG seed and the toolkit version.
  It is deterministic, so two runs with the same config and inputs give byte-identical tables.
- a **manifest** (``manifest.json`` beside the tables): the same plus wall-clock start, end and
  duration, the command line and the host. Timings live here and not in the tables, because
  a timestamp inside a table would make byte-identical reruns impossible (ASSUMPTIONS.md A-047).

Checksums: SHA-256 for files up to ``hash_max_bytes`` (default 1 GiB). For larger files (the
per-chromosome BCFs are 4–31 GB), the checksum is taken from a ``SHA256SUMS`` file beside the
input when one exists, otherwise ``not_hashed`` with the size and mtime.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import platform
import socket
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__
from .config import Config

HASH_MAX_BYTES = 1 << 30
_HASH_CACHE: dict[tuple[str, int, int], str] = {}


def sha256_file(path: str | os.PathLike, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _sidecar_sha(path: Path) -> str | None:
    sums = path.parent / "SHA256SUMS"
    if not sums.is_file():
        return None
    try:
        for line in sums.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[-1].lstrip("*").split("/")[-1] == path.name:
                return parts[0]
    except OSError:
        return None
    return None


def describe_input(path: str, hash_max_bytes: int = HASH_MAX_BYTES) -> dict[str, object]:
    p = Path(path)
    if not p.exists():
        return {"path": str(p), "exists": False}
    st = p.stat()
    mtime = _dt.datetime.fromtimestamp(st.st_mtime, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rec: dict[str, object] = {"path": str(p), "exists": True, "size": st.st_size, "mtime": mtime}
    if p.is_dir():
        rec["checksum"] = "directory"
        return rec
    key = (str(p.resolve()), st.st_size, int(st.st_mtime))
    if key in _HASH_CACHE:
        rec["checksum"] = _HASH_CACHE[key]
    elif st.st_size <= hash_max_bytes:
        rec["checksum"] = "sha256:" + sha256_file(p)
        _HASH_CACHE[key] = rec["checksum"]
    else:
        side = _sidecar_sha(p)
        rec["checksum"] = f"sha256:{side} (from SHA256SUMS)" if side else "not_hashed:size_above_limit"
        _HASH_CACHE[key] = rec["checksum"]
    return rec


def git_state(root: Path | None = None) -> str:
    root = root or Path(__file__).resolve().parents[2]
    try:
        sha = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        ).stdout.strip()
        dirty = subprocess.run(
            ["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        return sha + ("-dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown (not a git checkout)"


@dataclass
class Provenance:
    """Collects what a stage read, and writes the header and manifest."""

    cfg: Config
    stage: str
    command: list[str] = field(default_factory=lambda: list(sys.argv))
    inputs: dict[str, dict[str, object]] = field(default_factory=dict)
    upstream: dict[str, str] = field(default_factory=dict)
    started: float = field(default_factory=time.time)
    notes: list[str] = field(default_factory=list)

    def add_input(self, role: str, path: str | None) -> None:
        if path:
            self.inputs[role] = describe_input(path)

    def add_upstream(self, role: str, path: Path) -> None:
        """An earlier stage's output that this stage read (recorded by checksum)."""
        if path.is_file():
            self.upstream[role] = f"{path.name} sha256:{sha256_file(path)[:16]}"

    def header_lines(self) -> list[str]:
        lines = [
            f"gvcal {__version__} · stage: {self.stage}",
            f"git commit: {git_state()}",
            f"config: {self.cfg.source_path or '(built-in defaults)'} · sha256:{self.cfg.sha256()[:16]}",
            f"seed: {self.cfg.seed}",
            f"af_source: {self.cfg.census.af_label} (allele frequencies from the callset itself; gnomAD v4.1 not used, A-021)",
        ]
        for role in sorted(self.inputs):
            r = self.inputs[role]
            if r.get("exists"):
                lines.append(f"input {role}: {r['path']} · {r['size']} bytes · mtime {r['mtime']} · {r['checksum']}")
            else:
                lines.append(f"input {role}: {r['path']} · MISSING")
        for role in sorted(self.upstream):
            lines.append(f"upstream {role}: {self.upstream[role]}")
        lines.append("wall-clock times: see manifest.json in this directory")
        return lines

    def write_manifest(self, directory: Path, outputs: list[str]) -> Path:
        from . import guards

        directory.mkdir(parents=True, exist_ok=True)
        end = time.time()
        rec = {
            "gvcal_version": __version__,
            "stage": self.stage,
            "command": self.command,
            "git_commit": git_state(),
            "config_path": self.cfg.source_path,
            "config_sha256": self.cfg.sha256(),
            "config": self.cfg.to_dict(),
            "config_warnings": self.cfg.warnings,
            "seed": self.cfg.seed,
            "inputs": self.inputs,
            "upstream": self.upstream,
            "outputs": sorted(outputs),
            "notes": self.notes,
            "started_utc": _dt.datetime.fromtimestamp(self.started, _dt.timezone.utc).isoformat(),
            "finished_utc": _dt.datetime.fromtimestamp(end, _dt.timezone.utc).isoformat(),
            "wall_clock_seconds": round(end - self.started, 3),
            "host": socket.gethostname(),
            "python": sys.version.split()[0],
            "platform": platform.platform(),
        }
        path = directory / "manifest.json"
        guards.check_write(path, self.cfg, self.cfg.eval_only_sources())
        tmp = path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(rec, indent=2, sort_keys=True, default=str) + "\n")
        os.replace(tmp, path)
        return path
