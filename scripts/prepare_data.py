"""Rebuild the graphs in data/graphs from their sources.

  python3 scripts/prepare_data.py grids
  python3 scripts/prepare_data.py cities DIR   DIR holds the *_net.tntp files of
                                               github.com/bstabler/TransportationNetworks
  python3 scripts/prepare_data.py dimacs DIR   DIR holds USA-road-t.X.gr.gz and USA-road-d.X.gr.gz
                                               for X = NY, BAY, COL

Output format: "n m", then one line "u v c1 c2" per arc, vertices numbered from 0. The queries of the
experiments are in data/queries and are not generated again.
"""

import gzip
import sys
from pathlib import Path

import networkx as nx
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "data" / "graphs"


def write(name, n, arcs):
    with open(OUT / f"{name}.gr", "w") as f:
        f.write(f"{n} {len(arcs)}\n")
        f.writelines(f"{u} {v} {a} {b}\n" for u, v, a, b in arcs)
    print(name, n, len(arcs))


def grid(side):
    """Four-connected grid with both costs uniform in 1..10."""
    rng = np.random.default_rng(side)
    arcs = []
    for row in range(side):
        for col in range(side):
            for r, c in ((row, col + 1), (row + 1, col), (row, col - 1), (row - 1, col)):
                if 0 <= r < side and 0 <= c < side:
                    costs = int(rng.integers(1, 11)), int(rng.integers(1, 11))
                    arcs.append((row * side + col, r * side + c, *costs))
    write(f"Grid{side}", side * side, arcs)


def read_tntp(path):
    """Arcs (from, to, length, free-flow time)."""
    lines = open(path).read().splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().startswith("~"))
    for line in lines[start + 1 :]:
        fields = line.replace(";", " ").split()
        if len(fields) >= 5:
            yield int(fields[0]) - 1, int(fields[1]) - 1, float(fields[3]), float(fields[4])


def city(name, path):
    """Largest strongly connected part. First cost: time in 1/100 minute. Second cost: length times
    1000 (-TD) or a random number in 1..100 (-TR)."""
    network = list(read_tntp(path))
    graph = nx.DiGraph((u, v) for u, v, _, _ in network)
    keep = sorted(max(nx.strongly_connected_components(graph), key=len))
    index = {v: i for i, v in enumerate(keep)}
    rng = np.random.default_rng(7)
    by_length, by_risk = [], []
    for u, v, length, minutes in network:
        if u in index and v in index and u != v:
            time = max(1, round(minutes * 100))
            by_length.append((index[u], index[v], time, max(1, round(length * 1000))))
            by_risk.append((index[u], index[v], time, int(rng.integers(1, 101))))
    write(f"{name}-TD", len(keep), by_length)
    write(f"{name}-TR", len(keep), by_risk)


def read_dimacs(path):
    n, arcs = 0, []
    with gzip.open(path, "rt") as f:
        for line in f:
            fields = line.split()
            if line.startswith("p"):
                n = int(fields[2])
            elif line.startswith("a"):
                arcs.append((int(fields[1]) - 1, int(fields[2]) - 1, int(fields[3])))
    return n, arcs


def dimacs(name, folder):
    n, time = read_dimacs(folder / f"USA-road-t.{name}.gr.gz")
    _, distance = read_dimacs(folder / f"USA-road-d.{name}.gr.gz")
    arcs = []
    for (u, v, t), (x, y, d) in zip(time, distance, strict=True):
        assert (u, v) == (x, y)
        if u != v:
            arcs.append((u, v, max(1, t), max(1, d)))
    write(f"DIMACS-{name}", n, arcs)


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else ""
    if kind == "grids":
        for side in (100, 200, 300, 400):
            grid(side)
    elif kind == "cities":
        for name in ("SiouxFalls", "Anaheim", "ChicagoSketch", "Austin", "Philadelphia", "Sydney"):
            city(name, Path(sys.argv[2]) / f"{name}_net.tntp")
    elif kind == "dimacs":
        for name in ("NY", "BAY", "COL"):
            dimacs(name, Path(sys.argv[2]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
