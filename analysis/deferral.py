"""Certificates that are bought during the search: plain deferral, hard budget, one at a time."""

import pandas as pd

from common import MAIN, RESULTS, save, select


def deferred():
    variants = [("CERT", K, 0) for K in (8, 16)]
    variants += [("DEFER", K, beta) for K in (8, 16) for beta in (1, 2)]
    rows = []
    for inst in MAIN:
        runs = pd.read_csv(RESULTS / "deferred" / f"{inst}.csv")
        boa = select(runs, "BOA")
        row = dict(inst=inst, q=len(boa), mism=(runs.match == 0).sum(), timeouts=runs.timeout.sum())
        for variant, K, beta in variants:
            run = select(runs[runs.beta == beta], variant, K).loc[boa.index]
            key = f"{variant}{K}_{beta}"
            row[f"w_{key}"] = boa.t_total.sum() / run.t_total.sum()
            row[f"worst_{key}"] = (boa.t_total / run.t_total).min()
            row[f"sw_{key}"] = run.switched.mean()
            row[f"dexp_{key}"] = (run.expansions > boa.expansions).sum()
        rows.append(row)
    return pd.DataFrame(rows)


def hard_budget():
    rows = []
    for inst in MAIN:
        runs = pd.read_csv(RESULTS / "hard_budget" / f"{inst}.csv")
        boa = select(runs, "BOA")
        cert, defer, safe = (select(runs, v).loc[boa.index] for v in ("CERT", "DEFER", "SAFE"))
        row = dict(inst=inst, q=len(boa), mism=(runs.match == 0).sum())
        row["w_cert"] = boa.t_total.sum() / cert.t_total.sum()
        row["w_defer"] = boa.t_total.sum() / defer.t_total.sum()
        row["w_safe"] = boa.t_total.sum() / safe.t_total.sum()
        row["worst_defer"] = (boa.t_total / defer.t_total).min()
        row["worst_safe"] = (boa.t_total / safe.t_total).min()
        row["sw"] = safe.switched.mean()
        row["cert_wins"] = (safe.winner == 1).sum() / max(1, safe.switched.sum())
        rows.append(row)
    return pd.DataFrame(rows)


def incremental():
    """SINC, LINC and TOPUP (see "certmos incremental") on the main instances and layered graphs."""
    cases = [(inst, [inst], 8) for inst in MAIN]
    for size in ("8_24", "12_32", "16_40"):
        graphs = [f"L_{size}_{seed}" for seed in range(101, 111)]
        cases += [(f"Layered {size}", graphs, K) for K in (8, 16)]

    rows = []
    for name, graphs, K in cases:
        folder = RESULTS / "incremental"
        runs = pd.concat([pd.read_csv(folder / f"{g}.csv").assign(graph=g) for g in graphs])
        boa = runs[runs.variant == "BOA"]
        run = {
            v: runs[(runs.variant == v) & (runs.K == K)].set_index(["graph", "qid"])
            for v in ("DEFER", "TOPUP", "SINC", "LINC", "CERT")
        }
        row = dict(inst=name, K=K, q=len(boa), front=boa.front.mean(), mismatch=(runs.match != 1).sum())
        for variant, r in run.items():
            row[f"{variant}_sw"] = boa.t_total.sum() / r.t_total.sum()
            row[f"{variant}_exp"] = r.expansions.sum() / boa.expansions.sum()
            row[f"{variant}_bought"] = (r.ncert > 0).mean()
            row[f"{variant}_ncert"] = r.ncert.mean()
        row["switched"] = row["TOPUP_bought"]
        row["topup_n"] = (run["TOPUP"].ncert > run["DEFER"].ncert).sum()
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(deferred(), "deferred")
    save(hard_budget(), "hard_budget")
    save(incremental(), "incremental")
