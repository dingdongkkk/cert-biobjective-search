"""Paths, instance lists and small helpers used by all analysis scripts."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
GRAPHS = ROOT / "data" / "graphs"
RESULTS = ROOT / "results"
SUMMARY = RESULTS / "summary"
FIGURES = RESULTS / "figures"

GRIDS = ["Grid100", "Grid200", "Grid300", "Grid400"]
CITIES = [f"{city}-{cost}" for cost in ("TR", "TD") for city in ("Austin", "Philadelphia", "Sydney")]
DIMACS = ["DIMACS-NY", "DIMACS-BAY", "DIMACS-COL"]
MAIN = GRIDS + CITIES + DIMACS
SMALL = [f"{city}-{cost}" for cost in ("TR", "TD") for city in ("SiouxFalls", "Anaheim", "ChicagoSketch")]
BUDGETS = [2, 4, 8, 16, 32]


def gmean(values):
    """Geometric mean of the positive finite values."""
    x = np.asarray(values, float)
    x = x[np.isfinite(x) & (x > 0)]
    return float(np.exp(np.log(x).mean())) if len(x) else np.nan


def select(runs, variant, K=None):
    """Rows of one search variant, indexed by query."""
    rows = runs[runs.variant == variant]
    if K is not None:
        rows = rows[rows.K == K]
    return rows.set_index("qid")


def paired(runs, variant, K, column):
    """The same column for BOA* and for a variant, on the queries both have."""
    a = select(runs, "BOA")[column]
    b = select(runs, variant, K)[column]
    common = a.index.intersection(b.index)
    return a.loc[common].to_numpy(float), b.loc[common].to_numpy(float)


def speedup(base, other):
    """Workload speed-up: total time of the baseline over total time of the variant."""
    return float(base.sum() / other.sum()) if len(base) else np.nan


def save(table, name):
    SUMMARY.mkdir(exist_ok=True)
    table.to_csv(SUMMARY / f"{name}.csv", index=False)
    print(f"\n{name}")
    print(table.round(3).to_string(index=False))
