"""Choosing the number of certificates per query, and the race on two cores.

Without arguments the script evaluates the decisions stored in results/policy/queries.csv. They
depend on a measured prediction time, so training again can change a few of them.

  python3 policy.py          evaluate the stored decisions
  python3 policy.py train    train again with whole networks held out, and print the result
"""

import sys
import time

import numpy as np
import pandas as pd

from common import BUDGETS, MAIN, RESULTS, SMALL, save, select

CHOICES = [0] + BUDGETS  # 0 = plain BOA*
GATE = 20  # skip the models if BOA* should take less than GATE times the prediction time


def load():
    times, features = {}, {}
    for inst in MAIN + SMALL:
        runs = pd.read_csv(RESULTS / "static" / f"{inst}.csv")
        boa = select(runs, "BOA")
        table = {0: boa.t_total}
        for K in BUDGETS:
            table[K] = select(runs, "CERT", K).t_total
        times[inst] = pd.DataFrame(table)

        gap1 = np.log((boa.B1 - boa.A1) / boa.A1 + 1e-6)
        gap2 = np.log((boa.A2 - boa.B2) / boa.B2 + 1e-6)
        with open(RESULTS.parent / "data" / "graphs" / f"{inst}.gr") as f:
            n, m = map(int, f.readline().split())
        features[inst] = pd.DataFrame(
            dict(
                A1=np.log(boa.A1),
                B2=np.log(boa.B2),
                gap1=gap1,
                gap2=gap2,
                area=gap1 + gap2,
                hops1=np.log(boa.hops1 + 1),
                hops2=np.log(boa.hops2 + 1),
                settled=np.log(boa.settled + 1),
                n=np.log(n),
                degree=m / n,
            )
        )
    names = ["inst", "qid"]
    return pd.concat(times, names=names).clip(lower=1e-7), pd.concat(features, names=names)


def network(inst):
    """TR and TD versions of a city share a network and are held out together."""
    return inst.removesuffix("-TR").removesuffix("-TD")


def folds(table):
    groups = table.index.get_level_values("inst").map(network).to_numpy()
    return [groups == g for g in np.unique(groups)]


def train(times, features):
    from sklearn.ensemble import HistGradientBoostingRegressor

    log_times = np.log(times)
    predicted = pd.DataFrame(index=times.index, columns=CHOICES, dtype=float)
    seconds = []
    for test in folds(times):
        total = 0
        for K in CHOICES:
            model = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=15, random_state=0)
            model.fit(features[~test], log_times.loc[~test, K])
            start = time.perf_counter()
            predicted.loc[test, K] = model.predict(features[test])
            total += (time.perf_counter() - start) / test.sum()
        seconds.append(total)
    cost = np.mean(seconds)

    gate = pd.Series(False, index=times.index)
    for test in folds(times):
        line = np.polyfit(features.settled[~test], log_times.loc[~test, 0], 1)
        gate[test] = np.exp(np.polyval(line, features.settled[test])) > GATE * cost
    best = predicted.idxmin(axis=1).astype(int)
    sure = predicted[0] - predicted.min(axis=1) >= np.log(1.1)  # at least 10% faster
    return pd.DataFrame(dict(K=best.where(gate, 0), Kc=best.where(gate & sure, 0), gate=gate, inf_ms=cost * 1e3))


def threshold_rule(times, area):
    """One feature: K certificates if the area between the extreme solutions is large enough."""
    chosen = pd.Series(0, index=times.index)
    for test in folds(times):
        known, known_area = times[~test], area[~test]
        options = [
            (np.where(known_area > limit, known[K], known[0]).sum(), K, limit)
            for K in BUDGETS
            for limit in np.quantile(known_area, np.linspace(0, 1, 41))
        ]
        _, K, limit = min(options, key=lambda option: option[0])
        chosen[test] = np.where(area[test] > limit, K, 0)
    return chosen


def evaluate(times, features, decisions):
    def pick(K):
        return pd.Series([times.at[i, k] for i, k in K.items()], index=times.index)

    prediction = np.where(decisions.gate, decisions.inf_ms / 1e3, 0)
    best_fixed = pd.Series(0, index=times.index)
    for test in folds(times):
        best_fixed[test] = times[~test].sum().idxmin()

    result = pd.DataFrame(dict(boa=times[0], fixed=pick(best_fixed)))
    result["threshold"] = pick(threshold_rule(times, features.area))
    result["learned"] = pick(decisions.K) + prediction
    result["conservative"] = pick(decisions.Kc) + prediction
    result["race"] = result[["boa", "conservative"]].min(axis=1)
    result["oracle"] = times.min(axis=1)
    print("all queries", (result.boa.sum() / result.drop(columns="boa").sum()).round(3).to_dict())
    total = result.groupby(level="inst").sum()
    return total.drop(columns="boa").rdiv(total.boa, axis=0).reset_index()


def race():
    """Measured time of the race on two threads, relative to the faster of the two searches."""
    paths = sorted((RESULTS / "race").glob("*.csv"))
    runs = pd.concat([pd.read_csv(p) for p in paths])
    slowdown = runs.t_race / runs[["t_boa", "t_cert"]].min(axis=1)
    against_boa = (runs.t_pre + runs.t_boa) / (runs.t_pre + runs.t_race)
    print(f"race: {len(runs)} queries, median slowdown {slowdown.median():.3f}, worst {slowdown.max():.2f}")
    print(f"slower than BOA* on {(against_boa < 1).sum()}, worst speed-up {against_boa.min():.2f}")


if __name__ == "__main__":
    times, features = load()
    if sys.argv[1:] == ["train"]:
        print(evaluate(times, features, train(times, features)).round(3).to_string(index=False))
    else:
        stored = pd.read_csv(RESULTS / "policy" / "queries.csv", index_col=["inst", "qid"])
        save(evaluate(times, features, stored.loc[times.index]), "policy")
        race()
