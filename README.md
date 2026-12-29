# CERT: certified two-sided bounding for bi-objective search

Code, graphs and results for

> Rajeshwari B. S., Anubhav Kumar and Mohammed Sulaiman, "Certified Two-Sided Bounding for Exact Bi-Objective
> Heuristic Search."

Given a graph with two costs per arc, the solver finds every Pareto-optimal cost from a source to a target. BOA\*
is the baseline. CERT runs a few extra backward searches under weighted sums of the two costs. Each one gives a
lower bound at every vertex (a *certificate*) and one early solution (a *seed*), and together they prune labels
that BOA\* has to expand. The result is always the exact front.

## Quick start

Needs Linux, GCC or Clang with C++17, and Python 3.10 or newer for the scripts.

```sh
make            # builds ./certmos
make test       # compares all searches with brute force on small graphs, about 15 seconds

# first 10 queries on the 100 x 100 grid, with 8 certificates
head -10 data/queries/static/Grid100.q > q.txt
./certmos static data/graphs/Grid100.gr q.txt 8 8 60
```

The output is one CSV line per query and method. `expansions` is the number of expanded labels, `t_total` the
time in seconds, and `match=1` means that the front equals the one of BOA\*.

## Folders

| Folder | Content |
|---|---|
| `src` | The solver. Start with `corner_test.hpp` (the pruning test) and `search.hpp` (the search). |
| `tests` | Checks against brute force and against the counts predicted by the hierarchy theorem |
| `scripts` | Rebuild the graphs, run the experiments, generate the graph families of the proofs |
| `analysis` | Turn the raw results into the tables and figures |
| `data` | 19 graphs and the queries of every experiment |
| `results` | Raw output of the runs in the paper; `results/summary` holds the tables |
| `cert_enh` | CERT inside the public solver BOA\*enh+ (AGPL) |
| `controlled` | The separate study on layered graphs (AGPL) |

## Commands

| `certmos ...` | Arguments |
|---|---|
| `static` | `GRAPH QUERIES K_LIST K_ABLATION TIME_LIMIT [bounded\|full] [local\|all] [twophase]` |
| `deferred` | `GRAPH QUERIES K_LIST BETA_LIST TIME_LIMIT [Q]` |
| `incremental` | `GRAPH QUERIES K_LIST BETA_LIST TIME_LIMIT` |
| `race` | `GRAPH FILE TIME_LIMIT` |
| `amortized` | `GRAPH QUERIES K TIME_LIMIT` |
| `dynamic` | `GRAPH TARGET SOURCES K BATCHES BATCH_SIZE SEED TIME_LIMIT` |
| `one-to-all` | `GRAPH QUERIES TIME_LIMIT [MAX_LABELS]` |
| `place` | `GRAPH QUERIES K TIME_LIMIT` |
| `landmarks` | `GRAPH QUERIES LANDMARKS WEIGHTS TIME_LIMIT` |
| `selftest`, `qtest` | `N SEED` |
| `profile` | `GRAPH QUERIES K TIME_LIMIT` (use `make certmos-profile`) |

Each command is described above its function in `src/cmd_*.hpp`. A graph file starts with `n m`, followed by one
line `u v c1 c2` per arc. Vertices are numbered from 0 and costs are non-negative integers. A query file has one
pair `source target` per line.

Names in the `variant` column: `CERT` (certificates and seeds), `HS_ONLY` (certificates without seeds),
`SEEDS_ONLY`, `CERT_ALL` (all supported points), `TWOPHASE` and `TWOPHASE_WS` (two-phase method without and with
the weighted bound), `LSDPF` (fixed weights as seeds), `ABOA1` and `ABOAN` (single-weight rule), `DEFER`, `SAFE`
(deferral with a hard budget), `SINC`, `LINC` and `TOPUP` (certificates bought one at a time).

## Repeating the experiments

```sh
pip install -r requirements.txt

# tables and figures from the raw results, a few seconds each
cd analysis
python3 static.py           # main results, budget, difficulty, ablation
python3 baselines.py        # single-weight rule, two-phase method
python3 deferral.py         # certificates bought during the search
python3 shared_targets.py   # many sources, changing costs, one-to-all
python3 certificates.py     # landmarks, placement, truncation, open list, profile
python3 external.py         # public solvers
python3 cert_enh.py         # CERT inside BOA*enh+
python3 controlled.py       # layered graphs
python3 policy.py           # number of certificates per query, race
python3 benchmark.py        # 2026 benchmark

# new runs, written to rerun/
cd ..
scripts/run_experiments.sh static
```

Expansions and fronts are deterministic, times are not. The recorded times come from a virtual machine with two
Intel Xeon cores and 7.8 GB of memory (GCC 13.3, `-O3 -march=native`); the runs in
`results/controlled` and `results/new_queries` were timed on an Apple M5.

Two things to know when comparing new runs with the recorded ones:

- **Ties.** Most recorded runs break ties between equal distances by vertex number. `CERT_TIES=plain` selects this
  rule, and `run_experiments.sh` sets it where it is needed. The default breaks ties by the other cost, which
  Proposition 5 and the runs in `results/incremental`, `results/baselines_exact_ties` and `results/new_queries` use.
- **Code version.** The timed runs used earlier builds of the solver. The code here merges them and was tidied
  afterwards. It was checked against the earlier builds on every command and against a sample of the recorded runs:
  fronts and expansions are the same.

`CERT_QUEUE=heap` replaces the bucket queue by a binary heap.

## Where the data comes from

| Data | Source |
|---|---|
| `Grid*` | Random costs, generated by `scripts/prepare_data.py grids` |
| Sioux Falls, Anaheim, Chicago Sketch, Austin, Philadelphia, Sydney | [Transportation Networks for Research](https://github.com/bstabler/TransportationNetworks). The second cost is the length (`-TD`) or random (`-TR`). |
| `DIMACS-*` | 9th DIMACS Implementation Challenge, travel time and distance |
| Benchmark graphs (not included) | [Multi-Objective-Search-Benchmarks](https://github.com/CRL-Technion/Multi-Objective-Search-Benchmarks), converted by `scripts/prepare_benchmark.py` |

Please cite the original sources when you use these graphs.

The public solvers in `results/external` are not included either:

| Folder | Code |
|---|---|
| `apex` | https://github.com/HanZhang39/A-pex |
| `mohs` | https://github.com/HanZhang39/MultiObjectiveSearch, commit 62fcfc2 |
| `biobj` | https://bitbucket.org/s-ahmadi/biobj, commit 195090052450 |
| `bda` | https://doi.org/10.5281/zenodo.24461185 |

They were built with `-O3 -march=native` and run without a heuristic of their own on the first queries of each
instance. `scripts/convert.py` writes their input formats.

## Licence

MIT (`LICENSE`), except `cert_enh` and `controlled`. These extend code under the GNU AGPL v3.0 and keep that
licence. `controlled/gen_capas.py` is the unmodified generator of Colebrook, Maristany de las Casas and
Sedeño-Noda (MIT, `controlled/LICENSE.gen_capas`). The graphs keep the terms of their sources.
