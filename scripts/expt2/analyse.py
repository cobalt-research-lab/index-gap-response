"""A-38 step 3: analyses (a)-(d) on the expanded experimental set (research/AMENDMENT_A38_experimental_expansion.md §5-6,
with the A-38a matching addendum). Post-review, new analyses; separate from the frozen H5.

Run: OMP_NUM_THREADS=1 .venv/bin/python -I scripts/expt2/analyse.py
Reads results/revision/experiment/build*/; writes results/revision/experiment/analysis/.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp import physics  # noqa: E402
from pennresp.analysis import band_relation, baselines, h5  # noqa: E402
from pennresp.constants import N_BOOT  # noqa: E402
from pennresp.stats import (ClusterIndex, boot_p_greater, boot_p_two_sided, holm, ols_intercept, ols_origin,  # noqa: E402
                            pct_ci, rng_for)

EXP = ROOT / "results/revision/experiment"
OUT = EXP / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
BANDS = json.load(open(ROOT / "results/calibrated_bands.json"))["bands"]
KEY = json.load(open(ROOT / "results/key_numbers.json"))
P_L_HAT = float(KEY["H1_p_hat"]["value"])           # 2.5216 (frozen H1 point estimate)
B = N_BOOT
D_A_MEANINGFUL, BETA_MEANINGFUL, MDARE_PP = 0.3, 0.15, 1.0

table = pd.read_csv(ROOT / "results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz")
P_all = table[table["pop__P_all"].astype(bool)].copy()
P_all["is_light"] = P_all["is_light"].astype(bool)
DFT_COLS = ["eps_O", "eps_M", "Eg_O", "Eg_M", "E_P", "u", "y", "family", "is_light"]
DFT = P_all.set_index("jid")[DFT_COLS + ["formula"]]
MB = None
h5_49 = pd.read_csv(ROOT / "results/raw/run_20261201T022312Z/06_experimental_h5/experimental_matches.csv")
JID49 = set(h5_49["jid"])


# ------------------------------------------------------------------ analysis sets
def aggregate(U, tiers, value_col="eps", unit_filter=None):
    """Per-jid value from the best allowed tier (A-38 §3 aggregation), from the unit table."""
    u = U[U["tier"].isin(tiers)]
    if unit_filter is not None:
        u = u[unit_filter(u)]
    rows = []
    for jid, g in u.groupby("jid"):
        best = next(t for t in ("Q1", "Q2", "Q3") if t in set(g["tier"]))
        gb = g[g["tier"] == best]
        rows.append({"jid": jid, "tier": best, "eps_exp": float(np.median(gb[value_col])), "n_units": len(gb),
                     "refs": " | ".join(gb["ref"]), "routes": ";".join(sorted(set(gb["route"]))),
                     "Eg_ref": float(gb["Eg_ref"].iloc[0])})
    s = pd.DataFrame(rows).set_index("jid").join(DFT, how="inner").reset_index()
    return s


def load_units(build):
    U = pd.read_csv(EXP / build / "units_all.csv")
    return U


U = load_units("build")
U0 = load_units("build_asfrozen")
mats = pd.read_csv(EXP / "build/crystals_A38.csv").set_index("jid")
EGV1 = mats["Eg_V1"].to_dict()
mats0 = pd.read_csv(EXP / "build_asfrozen/crystals_A38.csv").set_index("jid")
EGV1.update({k: v for k, v in mats0["Eg_V1"].to_dict().items() if k not in EGV1})

SETS = {
    "S_primary": aggregate(U, ["Q1", "Q2"]),
    "S_asfrozen": aggregate(U0, ["Q1", "Q2"]),
    "S_Q1": aggregate(U, ["Q1"]),
    "S_all": aggregate(U, ["Q1", "Q2", "Q3"]),
    "S_uncorr": aggregate(U, ["Q1", "Q2"], value_col="eps_uncorr"),
    "S_r25": aggregate(U, ["Q1", "Q2"], value_col="eps_r25"),
    "S_r75": aggregate(U, ["Q1", "Q2"], value_col="eps_r75"),
    "S_noR2": aggregate(U, ["Q1", "Q2"], unit_filter=lambda u: u["route"] != "R2_RII"),
}
SETS["S_new"] = SETS["S_primary"][~SETS["S_primary"]["jid"].isin(JID49)].copy()
SETS["S_H5overlap"] = SETS["S_all"][SETS["S_all"]["jid"].isin(JID49)].copy()
for k, s in SETS.items():
    s["Eg_V1"] = s["jid"].map(EGV1)
    s["y_exp"] = np.log((s["eps_O"] - 1) / (s["eps_exp"] - 1))
    with np.errstate(invalid="ignore"):
        s["u_V1"] = np.log(1 + (s["Eg_V1"] - s["Eg_O"]) / s["E_P"])
    s["Eg_mix"] = np.where(np.isfinite(s["Eg_V1"]), s["Eg_V1"], s["Eg_M"])
    s["Eg_mix_source"] = np.where(np.isfinite(s["Eg_V1"]), "matbench", "mbj")
    s["in_H5_49"] = s["jid"].isin(JID49)
    s.to_csv(OUT / f"set_{k}.csv", index=False)
DECISION_SETS = ["S_primary"]


# ------------------------------------------------------------------ statistics on an index
def stats_a(s):
    pe = ols_origin(s["u"], s["y_exp"])
    pf = ols_origin(s["u"], s["y"])
    v1 = s[np.isfinite(s["u_V1"])]
    p1 = ols_origin(v1["u_V1"], v1["y_exp"]) if len(v1) >= 3 else np.nan
    return {"p_exp_V2": pe, "p_eff_MBJ_same": pf, "D_a": pf - pe, "p_exp_V1": p1}


def moss(x, y):
    if len(x) < 3:
        return np.nan
    return ols_intercept(np.log(x), np.log(y - 1))[1]


def stats_b(s):
    b1 = s[np.isfinite(s["Eg_V1"])]
    out = {"beta_exp_b1": moss(b1["Eg_V1"], b1["eps_exp"]), "beta_OPT_b1": moss(b1["Eg_O"], b1["eps_O"]),
           "beta_MBJ_b1": moss(b1["Eg_M"], b1["eps_M"]),
           "beta_exp_b2": moss(s["Eg_mix"], s["eps_exp"]), "beta_OPT_b2": moss(s["Eg_O"], s["eps_O"]),
           "beta_MBJ_b2": moss(s["Eg_M"], s["eps_M"]), "beta_exp_MBJgap": moss(s["Eg_M"], s["eps_exp"])}
    for t in ("b1", "b2"):
        out[f"dbeta_exp_OPT_{t}"] = out[f"beta_exp_{t}"] - out[f"beta_OPT_{t}"]
        out[f"dbeta_exp_MBJ_{t}"] = out[f"beta_exp_{t}"] - out[f"beta_MBJ_{t}"]
    return out


def preds(s):
    D = s["Eg_M"].values - s["Eg_O"].values
    return {"B1_raw_OPT": np.sqrt(s["eps_O"].values), "B2_raw_MBJ": np.sqrt(s["eps_M"].values),
            "B3_OPT_penn_pL": np.sqrt(physics.apply_penn_law(s["eps_O"].values, D, s["E_P"].values, P_L_HAT)),
            "B4_OPT_penn_p2": np.sqrt(physics.apply_penn_law(s["eps_O"].values, D, s["E_P"].values, 2.0)),
            "B5_OPT_penn_p1": np.sqrt(physics.apply_penn_law(s["eps_O"].values, D, s["E_P"].values, 1.0)),
            "B6_Moss_95eV": (95.0 / s["Eg_M"].values) ** 0.25}


PRED_NAMES = ["B1_raw_OPT", "B2_raw_MBJ", "B3_OPT_penn_pL", "B4_OPT_penn_p2", "B5_OPT_penn_p1", "B6_Moss_95eV"]
THREE = ["B1_raw_OPT", "B2_raw_MBJ", "B3_OPT_penn_pL"]


def are_matrix(s):
    n = np.sqrt(s["eps_exp"].values)
    P = preds(s)
    return np.column_stack([np.abs(P[k] - n) / n for k in PRED_NAMES])


def stats_c_from(A, idx):
    m = np.median(A[idx], axis=0) * 100
    return dict(zip(["MdARE_" + k for k in PRED_NAMES], m))


def all_stats(s, idx=None):
    ss = s if idx is None else s.iloc[idx]
    out = {}
    out.update(stats_a(ss))
    out.update(stats_b(ss))
    A = are_matrix(ss)
    out.update(stats_c_from(A, np.arange(len(ss))))
    for i, a in enumerate(THREE):
        for b in THREE[i + 1:]:
            out[f"dMdARE_{a}_minus_{b}"] = out["MdARE_" + a] - out["MdARE_" + b]
    for k in PRED_NAMES[3:]:
        out[f"dMdARE_{k}_minus_B2_raw_MBJ"] = out["MdARE_" + k] - out["MdARE_B2_raw_MBJ"]
    return out


def bootstrap(s, name):
    ci = ClusterIndex(s["formula"].values)
    rng = rng_for("A38_" + name)
    rows = []
    for _ in range(B):
        rows.append(all_stats(s, ci.draw(rng)))
    return pd.DataFrame(rows)


def summarise(pt, bt, s, name):
    rows = []
    for k, v in pt.items():
        lo, hi = pct_ci(bt[k]) if bt[k].notna().sum() > 10 else (np.nan, np.nan)
        lo90, hi90 = pct_ci(bt[k], 0.90) if bt[k].notna().sum() > 10 else (np.nan, np.nan)
        rows.append({"set": name, "stat": k, "value": v, "ci_lo": lo, "ci_hi": hi, "ci90_lo": lo90, "ci90_hi": hi90,
                     "n": len(s), "n_formulas": s["formula"].nunique(),
                     "n_V1": int(np.isfinite(s["u_V1"]).sum()), "n_b1": int(np.isfinite(s["Eg_V1"]).sum())})
    return pd.DataFrame(rows)


results = []
boots = {}
for name, s in SETS.items():
    s = s.reset_index(drop=True)
    pt = all_stats(s)
    bt = bootstrap(s, name)
    boots[name] = bt
    results.append(summarise(pt, bt, s, name))
    if name in ("S_primary", "S_asfrozen"):
        bt.to_csv(OUT / f"bootstrap_draws_{name}.csv.gz", index=False)
R = pd.concat(results)
R.to_csv(OUT / "results_by_set.csv", index=False)

# ------------------------------------------------------------------ (d) light vs non-light (stratified)
def sci(x, level=0.95):
    x = np.asarray(x, float)
    return pct_ci(x, level) if np.isfinite(x).sum() >= 10 else (np.nan, np.nan)


def light_contrast(s, name):
    s = s.reset_index(drop=True)
    L, N = s[s["is_light"]].reset_index(drop=True), s[~s["is_light"]].reset_index(drop=True)
    keys = ["p_exp_V2", "p_eff_MBJ_same", "D_a", "beta_exp_b2", "beta_OPT_b2", "beta_MBJ_b2"] + \
        ["MdARE_" + k for k in THREE]
    ptL, ptN = all_stats(L), all_stats(N)
    ciL, ciN = ClusterIndex(L["formula"].values), ClusterIndex(N["formula"].values)
    rng = rng_for("A38_d_" + name)
    bl, bn = [], []
    for _ in range(B):
        bl.append(all_stats(L, ciL.draw(rng)))
        bn.append(all_stats(N, ciN.draw(rng)))
    bl, bn = pd.DataFrame(bl), pd.DataFrame(bn)
    rows = []
    for k in keys:
        dd = bl[k] - bn[k]
        rows.append({"set": name, "stat": k, "light": ptL[k], "light_ci_lo": sci(bl[k])[0],
                     "light_ci_hi": sci(bl[k])[1], "nonlight": ptN[k], "nonlight_ci_lo": sci(bn[k])[0],
                     "nonlight_ci_hi": sci(bn[k])[1], "diff_light_minus_nonlight": ptL[k] - ptN[k],
                     "diff_ci_lo": sci(dd)[0], "diff_ci_hi": sci(dd)[1], "p_two_sided": boot_p_two_sided(dd),
                     "n_light": len(L), "n_formulas_light": L["formula"].nunique(), "n_nonlight": len(N),
                     "n_formulas_nonlight": N["formula"].nunique()})
    return pd.DataFrame(rows), bl, bn


Dl = []
for name in ("S_primary", "S_asfrozen", "S_Q1", "S_all", "S_uncorr"):
    df, bl, bn = light_contrast(SETS[name], name)
    Dl.append(df)
    if name == "S_primary":
        boot_d = (bl, bn)
Dl = pd.concat(Dl)
Dl.to_csv(OUT / "light_vs_nonlight.csv", index=False)

# ------------------------------------------------------------------ H5 continuity (pennresp.analysis.h5 unchanged)
h5c = {}
for name in ("S_primary", "S_asfrozen"):
    s = SETS[name].copy()
    out, bdf, e = h5(P_all, s, P_L_HAT, BANDS)
    h5c[name] = out
json.dump(h5c, open(OUT / "h5_continuity.json", "w"), indent=1, default=float)
# SAP baselines function unchanged (B1-B6 vs B2), for continuity
bl_tab, pred_df = baselines(SETS["S_primary"].reset_index(drop=True), P_L_HAT)
bl_tab.to_csv(OUT / "baselines_sap_S_primary.csv", index=False)
pred_df.to_csv(OUT / "baseline_predictions_S_primary.csv", index=False)

# ------------------------------------------------------------------ decisions (S_primary) and Holm
prim = R[R["set"] == "S_primary"].set_index("stat")
bt = boots["S_primary"]
p_a = boot_p_greater(bt["D_a"])
p_b = boot_p_two_sided(bt["dbeta_exp_MBJ_b1"])
md = {k: prim.loc["MdARE_" + k, "value"] for k in THREE}
order = sorted(THREE, key=lambda k: md[k])
best, second = order[0], order[1]
dbest = bt["MdARE_" + best] - bt["MdARE_" + second]
p_c = boot_p_two_sided(dbest)
bl, bn = boot_d
dd = bl["D_a"] - bn["D_a"]
p_d = boot_p_two_sided(dd)
H = holm({"a": p_a, "b": p_b, "c": p_c, "d": p_d})


def ci(stat):
    return float(prim.loc[stat, "ci_lo"]), float(prim.loc[stat, "ci_hi"])


dec = {}
lo, hi = ci("D_a")
Da = float(prim.loc["D_a", "value"])
if lo > 0 and H["a"] < 0.05:
    dec["a"] = "experimental exponent below the OPT->MBJ exponent on the same crystals" + \
        (" (meaningfully, D_a >= 0.3)" if Da >= D_A_MEANINGFUL else " (D_a < 0.3: not meaningfully)")
elif lo <= 0:
    dec["a"] = "little credible evidence of a difference (CI of D_a includes 0)"
else:
    dec["a"] = "CI of D_a > 0 but Holm p >= 0.05 (inconclusive, multiplicity)"
plo, phi = ci("p_exp_V2")
rel = band_relation(plo, phi, BANDS)
if rel["L1"] in ("inside", "overlaps") and rel["L2"] == "below":
    dec["a_band"] = "p_exp consistent with L1"
elif rel["L1"] == "above" and rel["L2"] == "below":
    dec["a_band"] = "p_exp between L1 and L2"
elif rel["L2"] in ("inside", "overlaps") and rel["L1"] == "above":
    dec["a_band"] = "p_exp consistent with L2"
else:
    dec["a_band"] = "p_exp CI relation: " + json.dumps(rel)
dec["a_band_relation"] = rel
for lev in ("OPT", "MBJ"):
    for t in ("b1", "b2"):
        st = f"dbeta_exp_{lev}_{t}"
        v = float(prim.loc[st, "value"])
        l, h = ci(st)
        l9, h9 = float(prim.loc[st, "ci90_lo"]), float(prim.loc[st, "ci90_hi"])
        if l9 >= -BETA_MEANINGFUL and h9 <= BETA_MEANINGFUL:
            txt = f"equivalent to {lev} level (90% CI within +-0.15)"
        elif (l > 0 or h < 0) and abs(v) >= BETA_MEANINGFUL:
            txt = f"differs from {lev} level"
        else:
            txt = "inconclusive"
        if lev == "MBJ" and t == "b1" and txt.startswith("differs") and H["b"] >= 0.05:
            txt += " (but Holm p >= 0.05)"
        dec[f"b_{lev}_{t}"] = txt
not_dist = []
for other in THREE:
    if other == best:
        continue
    dd_ = bt["MdARE_" + best] - bt["MdARE_" + other]
    l, h = pct_ci(dd_)
    if not (h < 0 and abs(md[best] - md[other]) >= MDARE_PP):
        not_dist.append(other)
if not not_dist and H["c"] < 0.05:
    dec["c"] = f"{best} is best (lower MdARE than each other B1-B3 predictor by >= 1 pp, CI < 0, Holm p < 0.05)"
elif not not_dist:
    dec["c"] = f"{best} lowest MdARE; CI rule met but Holm p >= 0.05 (inconclusive, multiplicity)"
else:
    dec["c"] = f"{best} has the lowest MdARE point estimate, not distinguishable from " + ", ".join(not_dist)
dprim = Dl[(Dl["set"] == "S_primary")].set_index("stat")
nlf = int(dprim.loc["D_a", "n_formulas_light"])
dl_, dh_ = float(dprim.loc["D_a", "diff_ci_lo"]), float(dprim.loc["D_a", "diff_ci_hi"])
dv = float(dprim.loc["D_a", "diff_light_minus_nonlight"])
if nlf < 15:
    dec["d"] = f"descriptive only (light subset has {nlf} formulas < 15)"
elif (dl_ > 0 or dh_ < 0) and abs(dv) >= D_A_MEANINGFUL and H["d"] < 0.05:
    dec["d"] = "light-element crystals behave differently (D_a differs)"
else:
    dec["d"] = "little credible evidence that light-element crystals behave differently in D_a"
summary = {"label": "A-38 post-review new analyses (not confirmatory; frozen H5 unchanged)",
           "p_L_hat_used_for_B3": P_L_HAT, "bands": BANDS, "n_boot": B,
           "p_values_raw": {"a": p_a, "b": p_b, "c": p_c, "d": p_d}, "p_values_holm": H,
           "c_best": best, "c_second": second, "decisions": dec,
           "set_sizes": {k: {"crystals": len(v), "formulas": int(v["formula"].nunique()),
                             "light_crystals": int(v["is_light"].sum()),
                             "light_formulas": int(v.loc[v["is_light"], "formula"].nunique()),
                             "with_matbench_gap": int(np.isfinite(v["Eg_V1"]).sum()),
                             "tiers": v["tier"].value_counts().to_dict()} for k, v in SETS.items()}}
json.dump(summary, open(OUT / "summary.json", "w"), indent=1, default=float)
print(json.dumps(summary, indent=1, default=float))
