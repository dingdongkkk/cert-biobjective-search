# CERT inside BOA*enh+

BOA*enh+ is the one-thread solver of Colebrook, Maristany de las Casas and Sedeño-Noda (2026). The two files
here add certificates to it. They are derived from AGPL code, so this folder is under the GNU AGPL v3.0
(`LICENSE`) and not under the MIT licence of the rest of the repository.

| File | Derived from |
|---|---|
| `biobj_search_cert_enh.h` | `search/biobj_search_boa_enh+.h` |
| `cert_enh_driver.cpp` | `boa/boa_enh+_driver.cpp` |

## Build

1. Get the deposit, doi [10.5281/zenodo.24461185](https://doi.org/10.5281/zenodo.24461185), and run its
   `scripts/get_boa.sh` and `build.sh`. This creates the folder `boa_src`.
2. Copy the header to `boa_src/search/` and the driver to `boa_src/`.
3. In `boa_src`:

```sh
g++ -std=c++11 -O3 -march=native -DNDEBUG -pthread -fopenmp -I. -Isys -Iheuristics -Iutil -Isearch \
    -Idomains -I../tools cert_enh_driver.cpp -o ../bin/cert_enh
```

## Run

```sh
python3 scripts/convert.py to-dimacs data/graphs/Grid200.gr grid200.gr
CERT_K=16 CERT_AT=2 CERT_RESTRICT=1 BDA_FRONT_HASH=1 bin/cert_enh grid200.gr 101 20000
```

| Variable | Meaning | In the paper |
|---|---|---|
| `CERT_K` | number of certificates | 8, 16, 32 |
| `CERT_BETA` | 0 = buy up front, otherwise the deferral factor | 0 or 2 |
| `CERT_AT` | test labels when generated (1), when extracted (2) or both (3) | 2 |
| `CERT_RESTRICT` | 1 = search only vertices that can lie on a useful path | 1 |
| `CERT_LOCAL` | 0 = test all certificates at every corner | 1 (default) |

`results/cert_enh/final` holds three repetitions per query. The second field of each line is
`K beta at restrict`, or `boa` for the unmodified solver.
