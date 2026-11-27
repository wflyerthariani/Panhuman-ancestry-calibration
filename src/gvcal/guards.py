"""Runtime guards for the standing rules (brief §2.2, §2.3, §2.5, §6.8).

These are production code, not decoration:

- ``assert_not_training_path``: ClinVar, and anything derived from it, must never be written
  to a path that looks like a training corpus. This guard **always hard-fails**. No config
  flag disables it.
- ``assert_not_ephemeral``: outputs must not go to scratch or NVMe disks that are wiped when
  the instance stops. It refuses by default; ``guards.allow_ephemeral_output`` downgrades the
  refusal to a loud warning (tests only).
- ``assert_not_input``: the toolkit never writes over, or inside, its own inputs.

Every file the toolkit writes goes through ``check_write``.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Iterable

from .config import Config


class GuardError(RuntimeError):
    """A write was refused by a guard."""


class ClinVarGuardError(GuardError):
    """An evaluation-only (ClinVar-derived) frame was about to be written to a training-like path."""


class EphemeralPathError(GuardError):
    """An output was about to be written to a disk that is wiped on instance stop."""


class InputMutationError(GuardError):
    """A write targeted an input file or an input directory."""


def _resolved(path: str | os.PathLike) -> Path:
    """Absolute path with symlinks resolved as far as the path exists."""
    return Path(os.path.realpath(os.path.abspath(os.path.expanduser(str(path)))))


def matches_training_pattern(path: str | os.PathLike, patterns: Iterable[str]) -> str | None:
    """The first training-corpus pattern found in the resolved path (case-insensitive), or None.

    Both the path as given and its symlink-resolved form are checked, so a symlink cannot hide
    a training directory.
    """
    candidates = {os.path.abspath(os.path.expanduser(str(path))).lower(), str(_resolved(path)).lower()}
    for pat in patterns:
        p = pat.lower()
        if p and any(p in c for c in candidates):
            return pat
    return None


def assert_not_training_path(path: str | os.PathLike, patterns: Iterable[str], what: str = "ClinVar-derived data") -> None:
    """Refuse, always, to write evaluation-only data where a training corpus could pick it up."""
    hit = matches_training_pattern(path, patterns)
    if hit is not None:
        raise ClinVarGuardError(
            f"REFUSED: {what} must never be written to a training-corpus-like path. "
            f"{path!s} (resolved: {_resolved(path)}) matches the pattern {hit!r}. "
            "ClinVar is evaluation-only by standing rule; choose an output directory whose path "
            "contains none of: " + ", ".join(repr(p) for p in patterns)
        )


_WARNED: set[str] = set()


def ephemeral_prefix(path: str | os.PathLike, prefixes: Iterable[str]) -> str | None:
    rp = str(_resolved(path))
    ap = os.path.abspath(os.path.expanduser(str(path)))
    for pre in prefixes:
        pre_n = pre.rstrip("/")
        for cand in (rp, ap):
            if cand == pre_n or cand.startswith(pre_n + "/"):
                return pre
    return None


def assert_not_ephemeral(path: str | os.PathLike, prefixes: Iterable[str], allow: bool = False) -> None:
    hit = ephemeral_prefix(path, prefixes)
    if hit is None:
        return
    msg = (
        f"{path!s} is on an ephemeral disk ({hit}): files there are lost when the instance stops. "
        "Set out_dir to persistent storage."
    )
    if allow:
        if hit not in _WARNED:
            _WARNED.add(hit)
            print(f"[gvcal] WARNING: {msg} (allowed by guards.allow_ephemeral_output; warned once per run)", file=sys.stderr)
        return
    raise EphemeralPathError("REFUSED: " + msg)


def assert_not_input(path: str | os.PathLike, inputs: Iterable[str]) -> None:
    """Refuse to write to an input file, to its sidecars (``<input>.csi``, ``.tbi``, ``.fai`` ...),
    or inside an input that is a directory."""
    target = _resolved(path)
    for inp in inputs:
        if not inp:
            continue
        ip = _resolved(inp)
        if target == ip:
            raise InputMutationError(f"REFUSED: {target} is an input file; inputs are read-only")
        if target.parent == ip.parent and target.name.startswith(ip.name + "."):
            raise InputMutationError(f"REFUSED: {target} is a sidecar of the input {ip}")
        if ip.is_dir() and _is_within(target, ip):
            raise InputMutationError(f"REFUSED: {target} is inside the input directory {ip}")


def _is_within(child: Path, parent: Path) -> bool:
    try:
        child.relative_to(parent)
        return True
    except ValueError:
        return False


def check_output_dir(cfg: Config) -> None:
    """Run at the start of every command that writes."""
    out = cfg.out_dir
    assert_not_ephemeral(out, cfg.guards.ephemeral_prefixes, cfg.guards.allow_ephemeral_output)
    assert_not_input(out, cfg.input_paths().values())
    if cfg.eval_only_sources() & {s.name for s in cfg.labels if s.enabled and s.path}:
        assert_not_training_path(out, cfg.guards.training_patterns, "the output directory of a run that reads ClinVar")


def check_write(path: str | os.PathLike, cfg: Config, lineage: Iterable[str] = ()) -> None:
    """Called before every write. ``lineage`` names the label sources the content derives from."""
    assert_not_ephemeral(path, cfg.guards.ephemeral_prefixes, cfg.guards.allow_ephemeral_output)
    assert_not_input(path, cfg.input_paths().values())
    tainted = set(lineage) & cfg.eval_only_sources()
    if tainted:
        assert_not_training_path(path, cfg.guards.training_patterns, f"data derived from {', '.join(sorted(tainted))}")


def open_input(path: str | os.PathLike, mode: str = "rb"):
    """Open an input strictly read-only."""
    if any(c in mode for c in "wax+"):
        raise InputMutationError(f"REFUSED: inputs are opened read-only, not with mode {mode!r}")
    return open(path, mode)
