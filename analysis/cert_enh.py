"""CERT added to BOA*enh+, the fastest public one-thread solver: time and memory.

A configuration "K beta at restrict" holds the values of CERT_K, CERT_BETA, CERT_AT and
CERT_RESTRICT (see cert_enh/README.md). "boa" is the unmodified solver.
"""

import json
import re

import numpy as np
import pandas as pd

from common import RESULTS, save

FOLDER = RESULTS / "cert_enh"
CONFIGS = ["8 0 2 1", "16 0 2 1", "32 0 2 1", "16 2 2 1"]


def family(inst):
    if inst.startswith("grid"):
        return "Random-cost grids"
    if inst.startswith("guards"):
        return "Game maps (Guards)"
    return {"NY": "DIMACS NY (benchmark)", "DIMACS-COL": "DIMACS COL"}.get(inst, inst)


def load_times():
    """Median time of the three repetitions, one row per graph and query."""
    rows = []
    for path in sorted((FOLDER / "final").glob("*.txt")):
        for line in open(path):
            if "unreachable" in line:
                continue
            q, config, _, output = line.split("|", 3)
            time = float(re.search(r"total_wall_s=([0-9.]+)", output)[1])
            size, front = re.search(r"FRONTHASH \w+ n=(\d+) h=(\w+)", output).groups()
            switched = re.search(r"switched=(\d)", output)
            rows.append((path.stem, int(q), config.strip(), time, int(size), front, int(switched[1]) if switched else 0))
    runs = pd.DataFrame(rows, columns=["inst", "q", "config", "t", "n", "hash", "switched"])
    assert (runs.groupby(["inst", "q"]).hash.nunique() == 1).all(), "different fronts"
    runs["fam"] = runs.inst.map(family)
    return runs


def times(runs):
    medians = runs.groupby(["fam", "inst", "q", "config"]).t.median().unstack()
    rows = []
    for name, t in medians.groupby(level="fam"):
        part = runs[runs.fam == name]
        front = part[part.config == "boa"].groupby(["inst", "q"]).n.first().mean()
        row = dict(fam=name, queries=len(t), front=front, boa=t.boa.sum())
        for config in CONFIGS:
            ratio = t.boa / t[config]
            row[config] = t.boa.sum() / t[config].sum()
            row[f"{config}_wins"] = (ratio > 1).sum()
            row[f"{config}_worst"] = ratio.min()
            row[f"{config}_best"] = ratio.max()
            row[f"{config}_sw"] = part[part.config == config].groupby(["inst", "q"]).switched.max().mean()
        rows.append(row)
    return pd.DataFrame(rows), medians


def grid_interval(medians, rounds=10000):
    """Bootstrap interval over the 49 grids for K = 16 up front."""
    t = medians.loc["Random-cost grids"]
    boa, cert = t.boa.to_numpy(), t["16 0 2 1"].to_numpy()
    rng = np.random.default_rng(20261219)
    picks = [rng.choice(len(boa), len(boa)) for _ in range(rounds)]
    low, high = np.percentile([boa[k].sum() / cert[k].sum() for k in picks], [2.5, 97.5])
    print(f"\n49 grids, K = 16: {boa.sum() / cert.sum():.2f} [{low:.2f}, {high:.2f}]")


def memory():
    """Peak resident memory of the processes, graph included."""
    runs = pd.DataFrame([r for p in sorted((FOLDER / "memory").glob("*.json")) for r in json.loads(p.read_text())])
    runs = runs[runs.h != "unreach"]
    runs["fam"] = runs.inst.str.removeprefix("bench-").map(family)
    peak = runs.pivot(index=["fam", "inst", "q"], columns="cfg", values="maxrss_kb").dropna()
    rows = []
    for name, m in peak.groupby(level="fam"):
        up_front, deferred = m.k16 / m.boa, m.k16d / m.boa
        row = dict(fam=name, queries=len(m))
        row.update(boa_mb_max=m.boa.max() / 1024, k16_mb_max=m.k16.max() / 1024, k16d_mb_max=m.k16d.max() / 1024)
        row.update(k16_ratio_med=up_front.median(), k16_ratio_max=up_front.max(), k16_ratio_min=up_front.min())
        row.update(k16d_ratio_med=deferred.median(), k16d_ratio_max=deferred.max())
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    table, medians = times(load_times())
    save(table, "cert_enh")
    grid_interval(medians)
    save(memory(), "cert_enh_memory")
