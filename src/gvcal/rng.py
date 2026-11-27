"""Deterministic random-number streams.

Every simulation draws from its own stream, derived from the configured seed and a text label
(for example ``"null/all/alphamissense/rare"``). Results then do not depend on the order in which
tables are computed, and two runs with the same seed give byte-identical outputs.
"""

from __future__ import annotations

import zlib

import numpy as np


def stream(seed: int, *labels: object) -> np.random.Generator:
    """A generator keyed by ``seed`` and an ordered sequence of labels."""
    keys = [int(seed) & 0xFFFFFFFF]
    for label in labels:
        keys.append(zlib.crc32(str(label).encode("utf-8")))
    return np.random.default_rng(np.random.SeedSequence(keys))
