"""Shared test configuration.

The repository holds two packages with different environments: ``ancal`` (environment.yml,
Python 3.11) and ``gvcal`` (environment-gvcal.yml, Python 3.12). Each environment collects only
the tests whose dependencies it has, so ``ancal``'s Stage 0 gate (``pytest -q`` in the ancal
env) is not broken by gvcal's tests, and vice versa.
"""

import importlib.util

GVCAL_TESTS = [
    "test_spread_validation.py",
    "test_power.py",
    "test_columns.py",
    "test_guards.py",
    "test_gvcal_config.py",
    "test_gvcal_pipeline.py",
    "test_gvcal_labels.py",
]
ANCAL_TESTS = [
    "test_budget.py",
    "test_config.py",
    "test_consequence.py",
    "test_dms_harmonize.py",
    "test_dms_inventory.py",
    "test_later_stages.py",
    "test_provenance.py",
    "test_reference.py",
    "test_samples.py",
]


def _have(*mods: str) -> bool:
    return all(importlib.util.find_spec(m) is not None for m in mods)


collect_ignore = []
if not _have("scipy", "click", "numpy", "pandas", "pyarrow", "yaml"):
    collect_ignore += GVCAL_TESTS
if not _have("polars", "pydantic", "requests"):
    collect_ignore += ANCAL_TESTS
