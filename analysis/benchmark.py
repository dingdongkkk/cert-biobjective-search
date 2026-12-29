"""The 2026 standardized benchmark (Peer et al.).

Give the path of the benchmark repository to compare our fronts with its reference fronts:
  python3 benchmark.py path/to/Multi-Objective-Search-Benchmarks
"""

import sys
from pathlib import Path

import pandas as pd

from common import RESULTS, ROOT, save, select

FOLDER = RESULTS / "benchmark"
FAMILIES = {
    "grid": ("Random-cost grids", "synthetic/random_cost_grid/pareto_fronts/2obj"),
    "guards": ("Guards (games)", "games/Guards/pareto_fronts/{map}"),
    "NY": ("DIMACS NY", "road/DIMACS/pareto_fronts/NY"),
    "panda2": ("Panda (robot)", "robot_motion/panda/pareto_fronts/panda-RRG_2"),
}


def read_front(path):
    return sorted(tuple(int(float(x)) for x in line.split()) for line in open(path) if line.strip())


def count_equal(inst, queries, references):
    names = (ROOT / "data" / "queries" / "benchmark" / f"{inst}.qid").read_text().split()
    return sum(
        read_front(FOLDER / "fronts" / inst / f"q{q}.txt") == read_front(references / f"query_{names[q]}.txt")
        for q in queries
    )


def main():
    repository = Path(sys.argv[1]) / "benchmarks" if len(sys.argv) > 1 else None
    rows = []
    for key, (name, reference) in FAMILIES.items():
        paths = sorted(FOLDER.glob(f"{key}*.csv"))
        runs = pd.concat([pd.read_csv(p).assign(inst=p.stem) for p in paths])
        boa = select(runs, "BOA")
        row = dict(family=name, maps=len(paths), q=len(boa), mism=(runs.match == 0).sum(), front_mean=boa.front.mean())
        if repository:
            row["ref_eq"] = sum(
                count_equal(inst, r.index, repository / reference.format(map=inst.removeprefix("guards-")))
                for inst, r in boa.groupby("inst")
            )
        for variant, column in (("CERT", "w_cert"), ("DEFER", "w_defer"), ("SAFE", "w_safe")):
            row[column] = boa.t_total.sum() / select(runs, variant).t_total.sum()
        rows.append(row)
    save(pd.DataFrame(rows), "benchmark")


if __name__ == "__main__":
    main()
