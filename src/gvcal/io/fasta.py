"""Random access to an uncompressed FASTA through its ``.fai`` index (read-only)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class _Entry:
    length: int
    offset: int
    line_bases: int
    line_width: int


class Fasta:
    def __init__(self, path: str):
        self.path = path
        fai = Path(path + ".fai")
        if not fai.is_file():
            raise FileNotFoundError(f"{path}.fai not found (index the FASTA with `samtools faidx`)")
        with open(path, "rb") as fh:
            if fh.read(2) == b"\x1f\x8b":
                raise ValueError(f"{path} is compressed; only uncompressed FASTA with .fai is supported")
        self.index: dict[str, _Entry] = {}
        for line in fai.read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 5:
                self.index[parts[0]] = _Entry(int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]))
        self._fh = open(path, "rb")

    def close(self) -> None:
        self._fh.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def contigs(self) -> dict[str, int]:
        return {k: v.length for k, v in self.index.items()}

    def fetch(self, contig: str, pos: int, length: int = 1) -> str:
        """Bases at 1-based ``pos`` .. ``pos + length - 1``, uppercased. '' if out of range."""
        e = self.index.get(contig)
        if e is None or pos < 1 or pos + length - 1 > e.length:
            return ""
        out = []
        p = pos - 1
        remaining = length
        while remaining > 0:
            line, col = divmod(p, e.line_bases)
            take = min(remaining, e.line_bases - col)
            self._fh.seek(e.offset + line * e.line_width + col)
            out.append(self._fh.read(take).decode("ascii", errors="replace"))
            p += take
            remaining -= take
        return "".join(out).upper()
