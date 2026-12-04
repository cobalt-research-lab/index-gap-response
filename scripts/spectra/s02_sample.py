"""A-37 step 2: deterministic, seeded, stratified sample (frozen in research/AMENDMENT_A37_spectra_plan.md §2).

P_L: candidates = P_L entries with both an OPT-LOPTICS and a TBMBJ zip. Strata = anion family x u quintile, with the
u quintile cut points taken over ALL 861 P_L entries of the frozen analysis table. N_L allocated proportionally to
stratum candidate counts (largest-remainder rounding, ties broken by stratum label). Within a stratum: random order
from rng = default_rng([20261130, crc32("A37_sample_P_L")]); an entry whose reduced formula is already selected is
only taken after all not-yet-selected formulas of that stratum (formula diversity first). Strata are processed in
sorted label order.
Placebo: candidates = placebo entries with both zips; strata = family x (eps_O below / at-or-above the placebo-candidate
median); N_PL allocated the same way with rng crc32("A37_sample_placebo").
Usage: .venv/bin/python -I scripts/spectra/s02_sample.py N_L N_PL
"""
import os
import sys
import zlib

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "revision", "spectra")
TABLE = os.path.join(ROOT, "results", "raw", "run_20261201T022312Z", "01_build", "analysis_table.csv.gz")
SEED = 20261130


def allocate(counts, n):
    tot = sum(counts.values())
    raw = {k: n * v / tot for k, v in counts.items()}
    base = {k: int(np.floor(x)) for k, x in raw.items()}
    rem = n - sum(base.values())
    order = sorted(raw, key=lambda k: (-(raw[k] - base[k]), k))
    for k in order[:rem]:
        base[k] += 1
    return {k: min(base[k], counts[k]) for k in base}


def draw(c, strat_col, n, name):
    rng = np.random.default_rng([SEED, zlib.crc32(name.encode())])
    counts = c.groupby(strat_col).size().to_dict()
    alloc = allocate(counts, n)
    chosen, formulas = [], set()
    for s in sorted(counts):
        g = c[c[strat_col] == s].sort_values("jid").reset_index(drop=True)
        perm = rng.permutation(len(g))
        g = g.iloc[perm]
        first = [r for _, r in g.iterrows() if r["formula"] not in formulas]
        # within the first pass, avoid picking two entries of one new formula before others
        seen, a, b = set(), [], []
        for r in first:
            (b if r["formula"] in seen else a).append(r)
            seen.add(r["formula"])
        rest = [r for _, r in g.iterrows() if r["formula"] in formulas]
        pick = (a + b + rest)[: alloc[s]]
        for r in pick:
            chosen.append(r["jid"])
            formulas.add(r["formula"])
    return chosen, alloc


def main(n_L, n_P):
    t = pd.read_csv(TABLE)
    c = pd.read_csv(os.path.join(OUT, "candidates.csv"))
    c = c[c["has_both"]].merge(t[["jid", "eps_O", "Eg_O", "Delta", "y"]].rename(columns={"y": "_y_unused"}),
                               on="jid").drop(columns="_y_unused")
    q = np.quantile(t.loc[t["pop__P_L"], "u"], [0.2, 0.4, 0.6, 0.8])
    L = c[c["pop"] == "P_L"].copy()
    L["uq"] = 1 + np.searchsorted(q, L["u"].values, side="right")
    L["stratum"] = L["family"] + "|uQ" + L["uq"].astype(str)
    P = c[c["pop"] == "placebo"].copy()
    med = float(np.median(P["eps_O"]))
    P["stratum"] = P["family"] + "|eps" + np.where(P["eps_O"] >= med, "Hi", "Lo")
    sL, aL = draw(L, "stratum", n_L, "A37_sample_P_L")
    sP, aP = draw(P, "stratum", n_P, "A37_sample_placebo")
    S = pd.concat([L[L["jid"].isin(sL)], P[P["jid"].isin(sP)]])
    S["pair_bytes"] = S["size_O"] + S["size_M"]
    S = S.sort_values(["pop", "jid"])
    cols = ["jid", "formula", "family", "pop", "stratum", "nat", "u", "eps_O", "Eg_O", "Delta",
            "url_O", "size_O", "md5_O", "url_M", "size_M", "md5_M", "pair_bytes"]
    S[cols].to_csv(os.path.join(OUT, "sample.csv"), index=False)
    pd.DataFrame([{"pop": "P_L", "stratum": k, "allocated": v} for k, v in aL.items()] +
                 [{"pop": "placebo", "stratum": k, "allocated": v} for k, v in aP.items()]).to_csv(
        os.path.join(OUT, "sample_allocation.csv"), index=False)
    print("u quintile cuts (all P_L):", q, "placebo eps_O median:", med)
    print(S.groupby("pop").agg(n=("jid", "size"), formulas=("formula", "nunique"), MB=("pair_bytes", "sum")))
    print("total planned MB", S["pair_bytes"].sum() / 1e6)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
