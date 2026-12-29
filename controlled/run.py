"""Run the controlled study in the folder that holds host, lex and lifo (see build.py).

  python3 run.py layered OUT.csv                   30 layered graphs
  python3 run.py grids OUT.csv FOLDER              eight grids of the deposit (instances/grids2019)
  python3 run.py tasks OUT.csv GRAPH TASKS NAME    benchmark queries, plain BOA*enh+ against CERT;
                                                   GRAPH in DIMACS format, TASKS from the deposit

Every graph is solved three times by each algorithm, in random order within each repetition.
"""

import csv
import hashlib
import os
import random
import re
import subprocess
import sys
from pathlib import Path

MODES = {"host": "0", "seeds": "1", "single": "2", "multi": "3"}
GRID_SIZES = [(300, 300), (300, 350), (350, 300), (300, 400), (300, 450), (300, 500), (300, 550), (300, 600)]


def solve(algorithm, *arguments):
    program = "./host" if algorithm in MODES else f"./{algorithm}"
    environment = dict(os.environ, BDA_FRONT_HASH="1", MODE=MODES.get(algorithm, "0"))
    run = subprocess.run([program, *arguments], capture_output=True, text=True, check=True, env=environment)
    output = run.stdout + run.stderr
    front = re.search(r"n=(\d+) h=(\w+)", output)
    if not front:  # target unreachable
        return ("0", "unreachable"), [], ("", "")
    times = re.findall(r"(?:setup|search|total)_wall_s=([\d.]+)", output)
    counts = re.search(r"expansions=(\d+) built=(\d+)", output)
    return front.groups(), times, counts.groups() if counts else ("", "")


def compare(graphs, out):
    rng = random.Random(26122026)
    header = "width depth seed run position algorithm size hash setup search total expansions built sha256"
    out.writerow(header.split())
    for (width, depth, seed), content in graphs:
        Path("case.gr").write_bytes(content)
        fronts = set()
        for repetition in range(3):
            order = [*MODES, "lex", "lifo"]
            rng.shuffle(order)
            for position, algorithm in enumerate(order):
                front, times, counts = solve(algorithm, "case.gr")
                fronts.add(front)
                digest = hashlib.sha256(content).hexdigest()
                out.writerow([width, depth, seed, repetition, position, algorithm, *front, *times, *counts, digest])
        assert len(fronts) == 1, (width, depth, seed, fronts)
        print(width, depth, seed, *fronts, flush=True)


def layered():
    generator = str(Path(__file__).with_name("gen_capas.py"))
    for width, depth in ((8, 24), (12, 32), (16, 40)):
        for seed in range(101, 111):
            command = [sys.executable, generator, str(width), str(depth), str(seed)]
            yield (width, depth, seed), subprocess.check_output(command)


def grids(folder):
    for width, depth in GRID_SIZES:
        path = next(Path(folder).glob(f"grid2D_{width}_{depth}_*.antonio"))
        yield (width, depth, 0), path.read_bytes()


def tasks(graph, path, name, out):
    out.writerow("id source target algorithm size hash setup search total expansions built".split())
    for line in open(path):
        _, query, instance, source, target, *_ = line.split()
        if Path(instance).stem != name:
            continue
        results = {algorithm: solve(algorithm, graph, source, target) for algorithm in ("host", "multi")}
        assert results["host"][0] == results["multi"][0], query
        for algorithm, (front, times, counts) in results.items():
            out.writerow([query, source, target, algorithm, *front, *times, *counts])


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    kind, target, *rest = sys.argv[1:]
    with open(target, "w", newline="") as f:
        out = csv.writer(f)
        if kind == "layered":
            compare(layered(), out)
        elif kind == "grids":
            compare(grids(*rest), out)
        elif kind == "tasks":
            tasks(*rest, out)


if __name__ == "__main__":
    main()
