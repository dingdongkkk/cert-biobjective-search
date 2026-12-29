"""Controlled study on layered graphs and eight grids of Colebrook et al. (results/controlled).

host    BOA*enh+                       seeds   seeds without certificates
single  seeds and one certificate      multi   seeds and 16 certificates
lex, lifo   BDA+ with its two queues
"""

import numpy as np
import pandas as pd

from common import RESULTS, save

FOLDER = RESULTS / "controlled"


def load(*names):
    runs = pd.concat([pd.read_csv(FOLDER / f"{name}.csv") for name in names])
    graph = ["width", "depth", "seed"]
    assert (runs.groupby(graph).hash.nunique() == 1).all(), "different fronts"
    return runs.groupby(graph + ["algorithm"])[["total", "expansions", "size"]].median().unstack()


def summarise(name, d):
    row = dict(graphs=name, count=len(d), min_front=d["size"].host.min(), max_front=d["size"].host.max())
    for algorithm in ("seeds", "single", "multi", "lex", "lifo"):
        row[f"{algorithm}_speedup"] = d.total.host.sum() / d.total[algorithm].sum()
    for algorithm in ("seeds", "single", "multi"):
        row[f"{algorithm}_expansions"] = d.expansions[algorithm].sum() / d.expansions.host.sum()
    row["multi_wins"] = (d.total.multi < d.total.host).sum()
    return row


def interval(d, rounds=10000):
    """Bootstrap over graphs, separately within each width."""
    rng = np.random.default_rng(72026)
    groups = [g.to_numpy() for _, g in d.total[["host", "multi"]].groupby(level="width")]
    ratios = []
    for _ in range(rounds):
        sample = np.concatenate([g[rng.integers(len(g), size=len(g))] for g in groups]).sum(axis=0)
        ratios.append(sample[0] / sample[1])
    return np.percentile(ratios, [2.5, 97.5])


if __name__ == "__main__":
    layered, grids = load("layered"), load("grids", "grids_large")
    save(pd.DataFrame([summarise("layered", layered), summarise("grids", grids)]), "controlled")
    print("layered, 16 certificates: 95% interval", interval(layered).round(3))
