"""Main experiment: BOA*, CERT and the simple baselines on every query of every instance.

Writes summary.csv, wilcoxon.csv and free_certificates.csv, and draws the figures for the budget K,
the query difficulty and the ablation.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from common import BUDGETS, CITIES, DIMACS, FIGURES, GRAPHS, GRIDS, MAIN, RESULTS, SMALL
from common import gmean, paired, save, select, speedup

rng = np.random.default_rng(0)


def load(inst):
    runs = pd.read_csv(RESULTS / "static" / f"{inst}.csv")
    for column in ("t_pre", "t_search", "t_total"):
        runs[column] = runs[column].clip(lower=1e-7)
    return runs


def bootstrap_interval(ratios, rounds=2000):
    """95% interval for the geometric mean."""
    logs = np.log(ratios)
    means = [rng.choice(logs, len(logs)).mean() for _ in range(rounds)]
    return tuple(np.exp(np.percentile(means, [2.5, 97.5])))


def summarise(inst, runs):
    with open(GRAPHS / f"{inst}.gr") as f:
        n, m = map(int, f.readline().split())
    boa = select(runs, "BOA")
    row = dict(inst=inst, n=n, m=m, q=len(boa), front=boa.front.mean(), front_max=boa.front.max())
    row["boa_exp"] = boa.expansions.mean()
    row["boa_ts"] = boa.t_search.mean() * 1e3
    row["boa_tt"] = boa.t_total.mean() * 1e3

    # exp: expansions relative to BOA*; ss, st: mean speed-up in search and total time;
    # sw: speed-up of the whole workload
    for K in BUDGETS:
        a, b = paired(runs, "CERT", K, "expansions")
        row[f"exp_{K}"] = gmean(b / np.maximum(a, 1))
        a, b = paired(runs, "CERT", K, "t_search")
        row[f"ss_{K}"] = gmean(a / b)
        if K == 32:
            row["ss_32_lo"], row["ss_32_hi"] = bootstrap_interval(a / b)
        a, b = paired(runs, "CERT", K, "t_total")
        row[f"st_{K}"] = gmean(a / b)
        row[f"sw_{K}"] = speedup(a, b)

    others = [("LSDPF", 8), ("TWOPHASE", None), ("CERT_ALL", None), ("SEEDS_ONLY", 8), ("HS_ONLY", 8)]
    for variant, K in others:
        a, b = paired(runs, variant, K, "expansions")
        row[f"{variant}_exp"] = gmean(b / np.maximum(a, 1))
        row[f"{variant}_expid"] = np.mean(a == b)
        row[f"{variant}_sw"] = speedup(*paired(runs, variant, K, "t_total"))
        row[f"{variant}_ssw"] = speedup(*paired(runs, variant, K, "t_search"))

    # On Grid400 the two-phase method ran on 12 queries only; compare CERT(8) on the same ones.
    both = runs[runs.qid.isin(select(runs, "TWOPHASE").index)]
    a, b = paired(both, "CERT", 8, "expansions")
    row["exp_8b"] = gmean(b / np.maximum(a, 1))
    row["sw_8b"] = speedup(*paired(both, "CERT", 8, "t_total"))
    row["tp_max_s"] = select(runs, "TWOPHASE").t_total.max()
    row["nise_dij"] = select(runs, "CERT_ALL").K.mean()
    return row


def significance(data):
    """Paired Wilcoxon tests on the times, with Holm's correction over all tests."""
    rows = []
    for K in (8, 32):
        for metric in ("t_search", "t_total"):
            for inst, runs in data.items():
                a, b = paired(runs, "CERT", K, metric)
                diff = b - a
                rank = pd.Series(np.abs(diff)).rank().to_numpy()
                effect = (rank[diff > 0].sum() - rank[diff < 0].sum()) / rank.sum()
                p = wilcoxon(a, b).pvalue
                rows.append(dict(K=K, metric=metric, inst=inst, n=len(a), p=p, rb=effect))
    table = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
    steps = len(table) - np.arange(len(table))
    table["p_holm"] = np.minimum(1, np.maximum.accumulate(steps * table.p))
    return table


def free_certificates(data):
    """Speed-up if building the certificates cost nothing."""
    rows = []
    for inst in MAIN:
        cert = select(data[inst], "CERT", 8)
        boa = select(data[inst], "BOA").loc[cert.index]
        total = boa.t_pre.sum() + boa.t_search.sum()
        cert_total = cert.t_pre.sum() + cert.t_search.sum()
        row = dict(inst=inst, now=total / cert_total)
        row["free"] = total / (boa.t_pre.sum() + cert.t_search.sum())
        row["search"] = boa.t_search.sum() / cert.t_search.sum()
        row["cert_share"] = (cert.t_pre.sum() - boa.t_pre.sum()) / cert_total
        rows.append(row)
    return pd.DataFrame(rows)


GROUPS = [
    ("Grids", GRIDS, "#1f77b4", "o"),
    ("Roads, random second cost", CITIES[:3], "#d95f02", "s"),
    ("Roads, length as second cost", CITIES[3:], "#1b9e77", "^"),
    ("DIMACS roads", DIMACS, "#7b3fa0", "D"),
]


def plot_budget(table):
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
    for label, group, color, marker in GROUPS:
        for i, inst in enumerate(group):
            row = table.loc[inst]
            style = dict(color=color, marker=marker, ms=3.5, lw=1, label=label if i == 0 else None)
            left.plot(BUDGETS, [row[f"exp_{K}"] for K in BUDGETS], **style)
            right.plot(BUDGETS, [row[f"ss_{K}"] for K in BUDGETS], **style)
    left.set_ylabel("expansions, CERT / BOA*")
    right.set_ylabel("search speed-up over BOA*")
    right.axhline(1, color="black", lw=0.6)
    for ax in (left, right):
        ax.set_xscale("log", base=2)
        ax.set_xticks(BUDGETS, BUDGETS)
        ax.set_xlabel("number of certificates K")
    left.legend(frameon=False, fontsize=7)
    fig.savefig(FIGURES / "budget.pdf")


def plot_difficulty(data):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True, layout="constrained")
    for ax, K in zip(axes, (8, 32)):
        for label, group, color, marker in GROUPS:
            pairs = [paired(data[inst], "CERT", K, "t_total") for inst in group]
            a = np.concatenate([p[0] for p in pairs])
            b = np.concatenate([p[1] for p in pairs])
            ax.scatter(a * 1e3, a / b, s=4, alpha=0.4, lw=0, color=color, marker=marker, label=label)
        ax.set(xscale="log", yscale="log", xlabel="BOA* total time per query (ms)", title=f"K = {K}")
        ax.axhline(1, color="black", lw=0.6)
    axes[0].set_ylabel("total speed-up over BOA*")
    axes[0].legend(frameon=False, fontsize=7, markerscale=2)
    fig.savefig(FIGURES / "difficulty.pdf")


def plot_ablation(table):
    fig, ax = plt.subplots(figsize=(7.2, 2.8), layout="constrained")
    x = np.arange(len(MAIN))
    bars = [
        ("HS_ONLY_exp", "certificates only", "#bbbbbb"),
        ("SEEDS_ONLY_exp", "seeds only", "#9ecae1"),
        ("LSDPF_exp", "LSDPF-style", "#fdae6b"),
        ("exp_8", "CERT, K = 8", "#1f4e79"),
    ]
    for i, (column, label, color) in enumerate(bars):
        ax.bar(x + (i - 1.5) * 0.2, table.loc[MAIN, column], 0.2, label=label, color=color)
    ax.set_xticks(x, MAIN, rotation=35, ha="right")
    ax.set_ylabel("expansions / BOA*")
    ax.legend(frameon=False, ncol=4, fontsize=7, loc="lower center", bbox_to_anchor=(0.5, 1))
    fig.savefig(FIGURES / "ablation.pdf")


def main():
    data = {inst: load(inst) for inst in MAIN + SMALL}
    runs = pd.concat(data.values())
    others = runs[runs.variant != "BOA"]
    print("queries", (runs.variant == "BOA").sum(), " runs compared with BOA*", len(others))
    print("different fronts", (others.match == 0).sum(), " timeouts", runs.timeout.sum())

    table = pd.DataFrame([summarise(inst, runs) for inst, runs in data.items()])
    save(table, "summary")
    save(significance(data), "wilcoxon")
    save(free_certificates(data), "free_certificates")

    FIGURES.mkdir(exist_ok=True)
    table = table.set_index("inst")
    plot_budget(table)
    plot_difficulty(data)
    plot_ablation(table)


if __name__ == "__main__":
    main()
