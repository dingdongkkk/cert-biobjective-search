"""Convert the bi-objective graphs of the 2026 standardized benchmark into our format.

  python3 scripts/prepare_benchmark.py REPOSITORY [DIMACS_DIR]

REPOSITORY is a clone of github.com/CRL-Technion/Multi-Objective-Search-Benchmarks. The New York graph
is only built if DIMACS_DIR holds the two USA-road files. Graphs go to data/benchmark (about 600 MB).
"""

import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "benchmark"
QUERIES = ROOT / "data" / "queries" / "benchmark"


def read(path):
    n, arcs = 0, []
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        for line in f:
            if line.startswith("a"):
                _, u, v, cost = line.split()
                arcs.append((int(u), int(v), int(cost)))
            elif line.startswith("p"):
                n = int(line.split()[2])
    return n, arcs


def convert(name, first, second):
    n, a = read(first)
    _, b = read(second)
    # Most files number the vertices from 1, the random-cost grids from 0.
    shift = 0 if min(min(u, v) for u, v, _ in a) == 0 else 1
    n = max(n + 1 - shift, max(max(u, v) for u, v, _ in a) + 1 - shift)
    with open(OUT / f"{name}.gr", "w") as f:
        f.write(f"{n} {len(a)}\n")
        for (u, v, c1), (x, y, c2) in zip(a, b, strict=True):
            assert (u, v) == (x, y)
            f.write(f"{u - shift} {v - shift} {c1} {c2}\n")
    print(name, n, len(a))


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    source = Path(sys.argv[1]) / "benchmarks"
    OUT.mkdir(parents=True, exist_ok=True)
    for path in sorted(QUERIES.glob("*.q")):
        kind, _, name = path.stem.partition("-")
        if kind == "grid":
            maps = source / "synthetic" / "random_cost_grid" / "maps" / "2obj"
            convert(path.stem, maps / f"{name}_cost1.gr", maps / f"{name}_cost2.gr")
        elif kind == "guards":
            maps = source / "games" / "Guards" / "maps" / name
            convert(path.stem, maps / f"{name}_c1.gr", maps / f"{name}_c2.gr")
        elif kind == "panda2":
            maps = source / "robot_motion" / "panda" / "maps" / "panda-RRG_2"
            convert(path.stem, maps / "graph_c1.gr", maps / "graph_c2.gr")
        elif kind == "NY" and len(sys.argv) > 2:
            roads = Path(sys.argv[2])
            convert(path.stem, roads / "USA-road-t.NY.gr.gz", roads / "USA-road-d.NY.gr.gz")


if __name__ == "__main__":
    main()
