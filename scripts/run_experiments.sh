#!/bin/bash
# Repeat the experiments of the paper. New results go to rerun/, in the same layout as results/.
#
#   scripts/run_experiments.sh             everything except the benchmark (about a day on one core)
#   scripts/run_experiments.sh static      one experiment, see the function names below
#
# CORE selects the processor core (default 0). Time limit per query: 300 s.
set -eu
cd "$(dirname "$0")/.."
make -s certmos

OUT=rerun
GRAPHS=data/graphs
QUERIES=data/queries
GRIDS="Grid100 Grid200 Grid300 Grid400"
CITIES="Austin-TR Philadelphia-TR Sydney-TR Austin-TD Philadelphia-TD Sydney-TD"
DIMACS="DIMACS-NY DIMACS-BAY DIMACS-COL"
SMALL="SiouxFalls-TR Anaheim-TR ChicagoSketch-TR SiouxFalls-TD Anaheim-TD ChicagoSketch-TD"
MAIN="$GRIDS $CITIES $DIMACS"
ROUTING="Austin-TR Philadelphia-TR Sydney-TR Grid200 Grid300 $DIMACS"

run() { taskset -c "${CORE:-0}" ./certmos "$@"; }

# static_run INSTANCE FOLDER ARGUMENTS...
# On Grid400 the two-phase method takes minutes per query, so it runs on the first 12 queries only.
static_run() {
    local inst=$1 dir=$OUT/$2; shift 2
    local graph=$GRAPHS/$inst.gr queries=$QUERIES/static/$inst.q
    if [ "$inst" = Grid400 ]; then
        run static "$graph" <(head -12 "$queries") "$@" bounded local twophase > "$dir/$inst.csv"
        run static "$graph" <(tail -n +13 "$queries") "$@" bounded local |
            awk -F, -v OFS=, 'NR > 1 { $1 += 12; print }' >> "$dir/$inst.csv"
    else
        run static "$graph" "$queries" "$@" bounded local twophase > "$dir/$inst.csv"
    fi
}

static() {
    mkdir -p $OUT/static
    for inst in $MAIN $SMALL; do CERT_TIES=plain static_run $inst static 2,4,8,16,32 8 300; done
}

baselines() {
    mkdir -p $OUT/baselines $OUT/baselines_exact_ties
    export CERT_ABOA=1 CERT_NO_LSDPF=1
    for inst in $MAIN $SMALL; do
        CERT_TIES=plain static_run $inst baselines 1,8 0 300
        static_run $inst baselines_exact_ties 1,8 0 300
    done
    unset CERT_ABOA CERT_NO_LSDPF
}

deferred() {
    mkdir -p $OUT/deferred $OUT/hard_budget
    export CERT_TIES=plain
    for inst in $MAIN; do
        run deferred $GRAPHS/$inst.gr $QUERIES/deferred/$inst.q 8,16 1,2 300 > $OUT/deferred/$inst.csv
        run deferred $GRAPHS/$inst.gr $QUERIES/deferred/$inst.q 8 2 300 3 > $OUT/hard_budget/$inst.csv
    done
    unset CERT_TIES
}

incremental() {
    mkdir -p $OUT/incremental $OUT/layered
    for inst in $MAIN; do
        run incremental $GRAPHS/$inst.gr $QUERIES/deferred/$inst.q 8 2 300 > $OUT/incremental/$inst.csv
    done
    for size in "8 24" "12 32" "16 40"; do
        for seed in $(seq 101 110); do
            name=L_${size/ /_}_$seed
            python3 controlled/gen_capas.py $size $seed | python3 scripts/convert.py from-dimacs $OUT/layered/$name
            run incremental $OUT/layered/$name.gr $OUT/layered/$name.q 8,16 2 600 > $OUT/incremental/$name.csv
        done
    done
}

shared() {
    mkdir -p $OUT/amortized $OUT/one_to_all $OUT/dynamic
    export CERT_TIES=plain
    for inst in $ROUTING; do
        for K in 8 16; do
            run amortized $GRAPHS/$inst.gr $QUERIES/amortized/$inst.q $K 120 > $OUT/amortized/${inst}_K$K.csv
        done
        run one-to-all $GRAPHS/$inst.gr $QUERIES/amortized/$inst.q 300 > $OUT/one_to_all/$inst.csv
    done
    for inst in Austin-TR Philadelphia-TR Sydney-TR Grid200; do
        arcs=$(head -1 $GRAPHS/$inst.gr | cut -d' ' -f2)
        run dynamic $GRAPHS/$inst.gr "$(cat $QUERIES/dynamic/$inst.target)" $QUERIES/dynamic/$inst.sources \
            8 20 $((arcs / 500)) 17 120 > $OUT/dynamic/$inst.csv
    done
    unset CERT_TIES
}

certificates() {
    mkdir -p $OUT/landmarks $OUT/placement
    export CERT_TIES=plain
    for inst in $MAIN; do
        run place $GRAPHS/$inst.gr $QUERIES/certificates/$inst.q 8 300 > $OUT/placement/$inst.csv
        run landmarks $GRAPHS/$inst.gr $QUERIES/certificates/$inst.q 8 8 300 > $OUT/landmarks/$inst.csv
    done
    unset CERT_TIES
}

open_list() {
    mkdir -p $OUT/open_list $OUT/profile
    make -s certmos-profile
    export CERT_TIES=plain
    for inst in $MAIN; do
        head -30 $QUERIES/static/$inst.q > $OUT/open_list/$inst.q
        taskset -c "${CORE:-0}" ./certmos-profile profile $GRAPHS/$inst.gr $OUT/open_list/$inst.q 8 300 \
            > $OUT/profile/$inst.csv
        [ $inst = Grid400 ] && continue
        for queue in heap bucket; do
            CERT_QUEUE=$queue run static $GRAPHS/$inst.gr $OUT/open_list/$inst.q 8 8 300 bounded local \
                > $OUT/open_list/${inst}_$queue.csv
        done
    done
    unset CERT_TIES
}

# Needs two free cores.
race() {
    mkdir -p $OUT/race
    for file in $QUERIES/race/*.txt; do
        inst=$(basename $file .txt)
        CERT_TIES=plain ./certmos race $GRAPHS/$inst.gr $file 300 > $OUT/race/$inst.csv
    done
}

# Needs the graphs from scripts/prepare_benchmark.py.
benchmark() {
    export CERT_TIES=plain
    for graph in data/benchmark/*.gr; do
        name=$(basename $graph .gr)
        mkdir -p $OUT/benchmark/fronts/$name
        FRONT_DIR=$OUT/benchmark/fronts/$name run deferred $graph $QUERIES/benchmark/$name.q 8 2 300 3 \
            > $OUT/benchmark/$name.csv
    done
    unset CERT_TIES
}

mkdir -p $OUT
if [ $# -eq 0 ]; then
    set -- static baselines deferred incremental shared certificates open_list race
fi
for experiment in "$@"; do $experiment; done
