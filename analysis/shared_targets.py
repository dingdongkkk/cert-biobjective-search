"""Many sources per target, changing arc costs, and the one-to-all search."""

import numpy as np
import pandas as pd

from common import DIMACS, RESULTS, gmean, save

ROUTING = ["Austin-TR", "Philadelphia-TR", "Sydney-TR", "Grid200", "Grid300"] + DIMACS
DYNAMIC = ["Austin-TR", "Philadelphia-TR", "Sydney-TR", "Grid200"]


def load_amortized(inst, K):
    runs = pd.read_csv(RESULTS / "amortized" / f"{inst}_K{K}.csv")
    boa = runs[runs.variant == "BOA"].set_index(["t", "s"])
    cert = runs[runs.variant == "CERT_UNI"].set_index(["t", "s"])
    return boa, cert.loc[boa.index]


def amortized():
    rows = []
    for inst in ROUTING:
        for K in (8, 16):
            boa, cert = load_amortized(inst, K)
            boa_search, cert_search = boa.t_search.clip(lower=1e-7), cert.t_search.clip(lower=1e-7)
            boa_fixed = boa.groupby("t").t_pre_target.first()
            cert_fixed = cert.groupby("t").t_pre_target.first()
            boa_total = boa_fixed.sum() + boa_search.sum()
            cert_total = cert_fixed.sum() + cert_search.sum()
            extra = (cert_fixed - boa_fixed).mean()
            saving = (boa_search - cert_search).groupby("t").mean().mean()

            row = dict(inst=inst, K=K, targets=len(boa_fixed), q=len(boa), front=boa.front.mean())
            row["exp_ratio"] = gmean(cert.expansions / boa.expansions.clip(lower=1))
            row["ss"] = gmean(boa_search / cert_search)
            row["e2e"] = boa_total / cert_total
            row["extra_ms"] = extra * 1e3
            row["saving_ms"] = saving * 1e3
            row["breakeven"] = extra / saving if saving > 0 else np.inf
            row["sources"] = len(boa) / len(boa_fixed)
            row["exact"] = int((cert.match == 1).all())
            rows.append(row)
    return pd.DataFrame(rows)


def one_to_all():
    rows = []
    for inst in sorted(ROUTING):
        runs = pd.read_csv(RESULTS / "one_to_all" / f"{inst}.csv")
        done = runs[runs.status == 0]
        row = dict(inst=inst, targets=len(runs), solved=len(done), mism=done.mismatch.sum())
        row["t_bda"] = done.t_bda.mean()
        row["perm"] = done.perm_labels.mean()
        for name, r in zip(("boa", "cert"), load_amortized(inst, 16)):
            row[f"{name}_src"] = r.t_search.mean()
            row[f"{name}_fixed"] = r.groupby("t").t_pre_target.first().mean()
            # number of sources per target below which one search per source is cheaper
            row[f"n_{name}"] = (row["t_bda"] - row[f"{name}_fixed"]) / row[f"{name}_src"]
        rows.append(row)
    return pd.DataFrame(rows)


def dynamic():
    updates = ("RECOMPUTE", "EXACT", "LAZY")
    boa_modes = [f"BOA_{u}" for u in updates]
    cert_modes = [f"CERT_{u}" for u in updates]
    rows = []
    for inst in DYNAMIC:
        runs = pd.read_csv(RESULTS / "dynamic" / f"{inst}.csv")
        runs["e2e"] = runs.t_update + runs.t_queries
        mean = runs.groupby("mode")[["t_update", "t_queries", "e2e"]].mean() * 1e3
        expansions = runs.groupby("mode").expansions.sum()
        row = dict(inst=inst, batches=runs.batch.nunique(), mismatches=runs.front_mismatch.sum())
        for mode in boa_modes + cert_modes:
            row[f"upd_{mode}"], row[f"q_{mode}"], row[f"e2e_{mode}"] = mean.loc[mode]
            row[f"sp_{mode}"] = mean.e2e["BOA_RECOMPUTE"] / mean.e2e[mode]
        row["best_vs_best"] = mean.e2e[boa_modes].min() / mean.e2e[cert_modes].min()
        row["best_cert"] = mean.e2e[cert_modes].idxmin()
        row["lazy_exp_loss"] = expansions["CERT_LAZY"] / expansions["CERT_EXACT"] - 1
        row["boa_lazy_exp_loss"] = expansions["BOA_LAZY"] / expansions["BOA_EXACT"] - 1
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(amortized(), "amortized")
    save(one_to_all(), "one_to_all")
    save(dynamic(), "dynamic")
