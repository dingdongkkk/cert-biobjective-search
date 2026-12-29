"""Side experiments on the certificates: landmarks, placement, truncation, open list, profile."""

import numpy as np
import pandas as pd

from common import MAIN, RESULTS, gmean, save, select

VERTEX_BYTES = 8 + 4 + 1 + 8 + 8  # distance, next arc, settled flag and two path costs per tree
LABEL_BYTES = 40


def compare(boa, run):
    """Mean expansion ratio and workload speed-up."""
    run = run.loc[boa.index]
    return gmean(run.expansions / boa.expansions.clip(lower=1)), boa.t_total.sum() / run.t_total.sum()


def landmarks_and_placement():
    rows = []
    for inst in MAIN:
        lm = pd.read_csv(RESULTS / "landmarks" / f"{inst}.csv")
        place = pd.read_csv(RESULTS / "placement" / f"{inst}.csv")
        boa = select(lm, "BOA")
        row = dict(inst=inst, q=len(boa), t_prep=lm.t_prep_graph.iloc[0])
        for variant in ("CERT", "LM_EXT", "LM_SEED"):
            row[f"exp_{variant}"], row[f"w_{variant}"] = compare(boa, select(lm, variant))
        boa = select(place, "BOA")
        for variant in ("NISE", "UNIFORM", "RANDOM"):
            row[f"pexp_{variant}"], row[f"pw_{variant}"] = compare(boa, select(place, variant))
        rows.append(row)
    return pd.DataFrame(rows)


def truncation():
    """Truncated against full trees, and two certificates per corner against all of them."""
    folder = RESULTS / "truncation"
    rows = []
    for inst in ("Grid100", "Philadelphia-TR", "Austin-TD"):
        usual = select(pd.read_csv(folder / f"{inst}.csv"), "CERT", 8)
        full = select(pd.read_csv(folder / f"{inst}_full_trees.csv"), "CERT", 8)
        every = select(pd.read_csv(folder / f"{inst}_all_certificates.csv"), "CERT", 8)
        usual = usual.loc[full.index]
        every = every.loc[full.index]
        row = dict(inst=inst, queries=len(full))
        row["same_expansions"] = (full.expansions == usual.expansions).mean()
        row["build_time_full_over_truncated"] = full.t_pre.sum() / usual.t_pre.sum()
        row["expansions_local_over_all"] = (usual.expansions / every.expansions).mean()
        rows.append(row)
    return pd.DataFrame(rows)


def open_list():
    """Bucket queue against a single binary heap."""
    rows = []
    for inst in MAIN:
        if inst == "Grid400":  # not part of this experiment
            continue
        heap, bucket = (pd.read_csv(RESULTS / "open_list" / f"{inst}_{q}.csv") for q in ("heap", "bucket"))
        row = dict(inst=inst, q=(heap.variant == "BOA").sum())
        search = {}
        for variant in ("BOA", "CERT"):
            h, b = select(heap, variant), select(bucket, variant)
            assert (h.front == b.front).all()
            row[f"{variant}_sp"] = h.t_search.sum() / b.t_search.sum()
            search[variant] = h.t_search.sum(), b.t_search.sum()
        row["ratio_heap"] = search["BOA"][0] / search["CERT"][0]
        row["ratio_bucket"] = search["BOA"][1] / search["CERT"][1]
        rows.append(row)
    return pd.DataFrame(rows)


def profile():
    """Share of the CERT(8) time per part, and an estimate of the working memory.

    The cost of reading the cycle counter is subtracted from every timed call.
    """
    rows = []
    for inst in MAIN:
        d = pd.read_csv(RESULTS / "profile" / f"{inst}.csv")
        hz = d.ghz[0] * 1e9
        read = d.rdtsc_ov[0]
        n, K = d.n[0], d.K[0]
        queue = (d.cert_pq - read * d.cert_pqops).clip(lower=0).sum() / hz
        corner = (d.cert_prune - read * d.cert_calls).clip(lower=0).sum() / hz
        search = (d.cert_cyc - read * (d.cert_pqops + d.cert_calls)).sum() / hz
        ideal, build = d.t_ideal.sum(), d.t_cert.sum()
        total = ideal + build + search

        row = dict(inst=inst, q=len(d), sh_ideal=ideal / total, sh_build=build / total)
        row["sh_corner"] = corner / total
        row["sh_open"] = queue / total
        row["sh_other"] = (search - corner - queue) / total
        boa_bytes = (2 * VERTEX_BYTES + 24) * n + LABEL_BYTES * d.boa_peak.max()
        cert_bytes = ((2 + K) * VERTEX_BYTES + 24 + 8 * K + 4) * n + LABEL_BYTES * d.cert_peak.max()
        row["mem_boa_mb"] = boa_bytes / 2**20
        row["mem_cert_mb"] = cert_bytes / 2**20
        row["mem_ratio"] = cert_bytes / boa_bytes
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(landmarks_and_placement(), "landmarks_and_placement")
    save(truncation(), "truncation")
    save(open_list(), "open_list")
    save(profile(), "profile")
