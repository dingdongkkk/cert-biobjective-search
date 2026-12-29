"""Our BOA* and CERT(8) against public solvers on the same queries.

apex   A*pex code base (BOA*, NAMOA*dr, A*pex with eps = 0)
mohs   newer code base of the same group (BOA* with buckets, LTMOA*, A-BOA*)
biobj  original BOA*enh and BOBA* of Ahmadi et al.
bda    BDA+, BOA*enh+ and BOBA*+ of Colebrook et al.
"""

import re

import numpy as np
import pandas as pd

from common import MAIN, RESULTS, gmean, save, select

FOLDER = RESULTS / "external"
WITHOUT_GRID400 = [inst for inst in MAIN if inst != "Grid400"]
TIME_LIMIT = 299


def ours(inst):
    runs = pd.read_csv(RESULTS / "static" / f"{inst}.csv")
    return select(runs, "BOA"), select(runs, "CERT", 8)


def apex():
    names = ["alg", "s", "t", "gen", "exp", "front", "t_search", "t_heur", "exp2"]
    solvers = ["BOA", "NAMOAdr", "Apex"]
    rows = []
    for inst in WITHOUT_GRID400:
        ext = {a: pd.read_csv(FOLDER / "apex" / f"{inst}_{a}.txt", sep="\t", names=names) for a in solvers}
        n = min(map(len, ext.values()))
        boa, cert = (r.head(n) for r in ours(inst))
        solved = np.all([ext[a].t_search[:n] < TIME_LIMIT for a in solvers], axis=0)
        boa, cert = boa[solved], cert[solved]
        ext = {a: e[:n][solved].set_index(boa.index) for a, e in ext.items()}

        row = dict(inst=inst, q=n, solved_all=solved.sum())
        row["fronts_equal"] = int(all((e.front == boa.front).all() for e in ext.values()))
        row["boa_exp_equal"] = (ext["BOA"].exp == boa.expansions).mean()
        for a, e in ext.items():
            row[f"{a}_vs_ours"] = gmean(e.t_search / boa.t_search.clip(lower=1e-7))
        fastest = pd.concat([e.t_search + e.t_heur for e in ext.values()], axis=1).min(axis=1)
        row["cert_vs_bestext_total"] = fastest.sum() / cert.t_total.sum()
        row["boa_vs_bestext_total"] = fastest.sum() / boa.t_total.sum()
        rows.append(row)
    return pd.DataFrame(rows)


def mohs():
    names = ["alg", "s", "t", "gen", "exp", "front", "t_search", "t_total"]
    rows = []
    for inst in WITHOUT_GRID400:
        row = dict(inst=inst)
        for solver in ("BOA", "LTMOAR", "ABOA"):
            path = FOLDER / "mohs" / f"{inst}_{solver}.txt"
            if not path.exists() or path.stat().st_size == 0:  # ran out of memory
                row[f"{solver}_n"] = 0
                continue
            ext = pd.read_csv(path, sep="\t", names=names)
            boa, cert = (r.head(len(ext)) for r in ours(inst))
            ext = ext.set_index(boa.index)
            solved = ext.t_search < TIME_LIMIT
            ext, boa, cert = ext[solved], boa[solved], cert[solved]
            row[f"{solver}_n"] = len(ext)
            row[f"{solver}_front_eq"] = int((ext.front == boa.front).all())
            row[f"{solver}_search_vs_ours"] = gmean(ext.t_search / boa.t_search.clip(lower=1e-7))
            row[f"{solver}_total_vs_ours"] = ext.t_total.sum() / boa.t_total.sum()
            row[f"{solver}_total_vs_cert8"] = ext.t_total.sum() / cert.t_total.sum()
        rows.append(row)
    return pd.DataFrame(rows)


def read_biobj(path):
    """Lines "query exit_code ..."; failed runs have fewer fields."""
    rows, failed = [], 0
    for line in open(path):
        p = line.split()
        if len(p) < 16 or p[1] != "0":
            failed += 1
            continue
        rows.append(dict(qid=int(p[0]), min1=int(p[7]), min2=int(p[9]), front=int(p[11]), t_total=float(p[14])))
    return pd.DataFrame(rows).set_index("qid"), failed


def biobj():
    rows = []
    for inst in WITHOUT_GRID400:
        boa, cert = ours(inst)
        row = dict(inst=inst)
        for solver in ("BOA_enh", "BOBA"):
            ext, failed = read_biobj(FOLDER / "biobj" / f"{inst}_{solver}.txt")
            common = ext.index.intersection(boa.index)
            ext, b, c = ext.loc[common], boa.loc[common], cert.loc[common]
            same = (ext.front == b.front) & (ext.min1 == b.A1) & (ext.min2 == b.B2)
            row[f"{solver}_n"] = len(ext) + failed
            row[f"{solver}_fail"] = failed
            row[f"{solver}_front_eq"] = int(same.all())
            row[f"ourBOA_tot_vs_{solver}"] = ext.t_total.sum() / b.t_total.sum()
            row[f"CERT_tot_vs_{solver}"] = ext.t_total.sum() / c.t_total.sum()
        rows.append(row)
    return pd.DataFrame(rows)


def front_hash(points):
    """64-bit FNV hash that the solvers of Colebrook et al. print for their fronts."""
    h = 1469598103934665603
    for point in sorted(points):
        for cost in point:
            h = ((h ^ cost) * 1099511628211) % 2**64
    return f"{h:016x}"


def bda():
    folder = FOLDER / "bda"
    rows = []
    for inst in WITHOUT_GRID400:
        boa, cert = ours(inst)
        hashes = {}
        for path in (folder / f"fronts_{inst}").glob("q*.txt"):
            points = [tuple(map(int, line.split()[:2])) for line in open(path)]
            hashes[int(path.stem[1:])] = front_hash(points)
        row = dict(inst=inst)
        for solver in ("bdapp_lex", "bdapp_lifo", "boa_enh+", "boba+"):
            time, same = {}, 0
            for line in open(folder / f"{inst}_{solver}.txt"):
                q = int(line.split("|")[0])
                total = re.search(r"total_wall_s=([0-9.]+)", line)
                found = re.search(r"FRONTHASH \w+ n=\d+ h=([0-9a-f]+)", line)
                if total and found:
                    time[q] = float(total[1])
                    same += hashes.get(q) == found[1]
            row[f"{solver}_n"] = len(time)
            row[f"{solver}_front_eq"] = same
            row[f"{solver}_vsBOA"] = sum(time.values()) / boa.t_total.loc[list(time)].sum()
            row[f"{solver}_vsCERT"] = sum(time.values()) / cert.t_total.loc[list(time)].sum()
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    save(apex(), "external_apex")
    save(mohs(), "external_mohs")
    save(biobj(), "external_biobj")
    save(bda(), "external_bda")
