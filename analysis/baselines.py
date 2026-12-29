"""The single-weight rule of A-BOA*_eps and the bounded two-phase method.

Reads results/baselines (plain ties, used in the paper). Run with "exact" to read
results/baselines_exact_ties, the same experiment with equal distances broken by the other cost.
"""

import sys

import numpy as np
import pandas as pd

from common import MAIN, RESULTS, SMALL, gmean, paired, save, select, speedup

VARIANTS = [
    ("ABOA1", "ABOA1", None),
    ("ABOA1F", "ABOA1F", None),
    ("ABOAN", "ABOAN", None),
    ("CERT1", "CERT", 1),
    ("CERT8", "CERT", 8),
    ("CERT_ALL", "CERT_ALL", None),
    ("TWOPHASE", "TWOPHASE", None),
    ("TWOPHASE_WS", "TWOPHASE_WS", None),
]


def summarise(inst, runs):
    row = dict(inst=inst, q=len(select(runs, "BOA")))
    for name, variant, K in VARIANTS:
        a, b = paired(runs, variant, K, "expansions")
        row[f"{name}_n"] = len(a)
        row[f"{name}_exp"] = gmean(b / np.maximum(a, 1))
        row[f"{name}_zero"] = np.mean(b == 0)
        row[f"{name}_expid"] = np.mean(a == b)
        row[f"{name}_sw"] = speedup(*paired(runs, variant, K, "t_total"))
        row[f"{name}_ssw"] = speedup(*paired(runs, variant, K, "t_search"))
    both = runs[runs.qid.isin(select(runs, "TWOPHASE_WS").index)]
    row["CERT8b_sw"] = speedup(*paired(both, "CERT", 8, "t_total"))
    row["tp_q"] = both.qid.nunique()
    return row


def main():
    exact = sys.argv[1:] == ["exact"]
    folder = RESULTS / ("baselines_exact_ties" if exact else "baselines")
    data = {inst: pd.read_csv(folder / f"{inst}.csv") for inst in MAIN + SMALL}
    runs = pd.concat(data.values())
    print("runs", len(runs), " different fronts", (runs.match != 1).sum(), " timeouts", runs.timeout.sum())
    save(pd.DataFrame([summarise(i, r) for i, r in data.items()]), folder.name)


if __name__ == "__main__":
    main()
