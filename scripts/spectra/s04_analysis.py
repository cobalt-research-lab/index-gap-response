"""A-37 step 4: validation (A37-e) and analyses A37-a..d exactly as frozen in research/AMENDMENT_A37_spectra_plan.md.

Reads results/revision/spectra/arrays/*.npz, sample.csv and the frozen analysis table; writes CSV/JSON results to
results/revision/spectra/. Run: OPENBLAS_NUM_THREADS=2 .venv/bin/python -I scripts/spectra/s04_analysis.py
"""
import json
import os
import sys
import zlib

import numpy as np
import pandas as pd
from scipy import stats as sps

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pennresp.stats import ClusterIndex, ols_origin, pct_ci  # noqa: E402
import progress  # noqa: E402
if os.environ.get("A37_OUT"):
    progress.write = lambda *a, **k: None

OUT = os.path.join(ROOT, "results", "revision", "spectra")
ARR = os.path.join(OUT, "arrays")
TABLE = os.path.join(ROOT, "results", "raw", "run_20261201T022312Z", "01_build", "analysis_table.csv.gz")
CONST = 37.132766
B = int(os.environ.get("A37_B", "4000"))
WOUT = os.environ.get("A37_OUT", OUT)  # test runs write elsewhere
SEED = 20261130
P_GRID = np.round(np.arange(0.0, 5.0 + 1e-9, 0.01), 2)
QS = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90]
PC2 = {"c10": 1.0652212532491088, "c50": 1.122468498416969, "c90": 1.227989879104256}
PAPER_H1 = {"p": 2.521623020818378, "lo": 2.4109449652057084, "hi": 2.644055757524907}
FROZEN_L2 = (2.0304425064982174, 2.555979758208512)


def rng(name):
    return np.random.default_rng([SEED, zlib.crc32(name.encode())])


def trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def cumtrapz(y, x):
    return np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])


def inv_e(E, f):
    return np.where(E > 0, f / np.where(E > 0, E, 1.0), 0.0)


def c_factor(E, e2, lo, hi):
    m = (E > 0) & (E >= lo) & (E <= hi)
    Em, w = E[m], e2[m] / E[m]
    if m.sum() < 3:
        return np.nan
    nw = trapz(w, Em)
    return (trapz(w / Em, Em) / nw) * np.sqrt(trapz(w * Em ** 2, Em) / nw)


def quantile_energy(E, W, q):
    i = int(np.argmax(W >= q))
    if i == 0:
        return float(E[0])
    w0, w1 = W[i - 1], W[i]
    return float(E[i - 1] + (q - w0) / (w1 - w0) * (E[i] - E[i - 1])) if w1 > w0 else float(E[i])


# ------------------------------------------------------------------ bootstrap helpers
def boot_counts(clusters, name):
    ci = ClusterIndex(clusters)
    return ci, ci.counts(rng(name), B)


def boot_ratio_of_sums(num, den, clusters, name):
    ci, cnt = boot_counts(clusters, name)
    sn = np.bincount(ci.inv, weights=num, minlength=ci.G)
    sd = np.bincount(ci.inv, weights=den, minlength=ci.G)
    return (cnt @ sn) / (cnt @ sd)


def boot_stat(df, fn, name):
    ci = ClusterIndex(df["formula"].values)
    g = rng(name)
    out = np.empty(B)
    for b in range(B):
        out[b] = fn(df.iloc[ci.draw(g)])
    return out


def ci_dict(point, boot):
    lo, hi = pct_ci(boot)
    return {"point": float(point), "ci_lo": lo, "ci_hi": hi}


def rule_k(lo, hi, tol=0.3):
    out = {}
    for k in (1, 2, 3):
        a, b = k - tol, k + tol
        if lo >= a and hi <= b:
            out[f"L{k}"] = "consistent"
        elif hi < a or lo > b:
            out[f"L{k}"] = "excludes"
        else:
            out[f"L{k}"] = "inconclusive"
    return out


def h1_rule(lo, hi, band):
    a, b = band
    if lo >= a and hi <= b:
        return "supported (CI inside L2 band)"
    if hi < a:
        return "rejected (CI entirely below L2 band)"
    if lo > b:
        return "rejected (CI entirely above L2 band)"
    return "inconclusive (CI overlaps an L2 band edge)"


# ------------------------------------------------------------------ main
def main():
    progress.write("running", 70, "A37-e validation")
    t = pd.read_csv(TABLE).set_index("jid")
    s = pd.read_csv(os.path.join(OUT, "sample.csv"))
    rows, val, spectra = [], [], {}
    for _, r in s.iterrows():
        jid = r["jid"]
        tr = t.loc[jid]
        v = {"jid": jid, "pop": r["pop"], "formula": tr["formula"], "excluded": False, "reason": ""}
        npz = os.path.join(ARR, f"{jid}.npz")
        if not os.path.exists(npz):
            v.update(excluded=True, reason="V0 download/parse failure")
            val.append(v)
            continue
        d = np.load(npz)
        reasons = []
        for lv, cols in (("O", ["eps_O_x", "eps_O_y", "eps_O_z"]), ("M", ["eps_M_x", "eps_M_y", "eps_M_z"])):
            E, e1, e2 = (d[f"{k}_{lv}"].astype(np.float64) for k in ("E", "e1", "e2"))
            if len(E) < 1000 or not np.all(np.diff(E) > 0):
                reasons.append(f"V0 grid {lv}")
                continue
            ref = tr[cols].values.astype(float)
            v1 = float(np.max(np.abs(d[f"e1first_{lv}"] - ref) / ref))
            kk = 1 + 2 / np.pi * trapz(inv_e(E, e2), E)
            v2 = float(abs(kk - e1[0]) / e1[0])
            v[f"V1_maxrel_{lv}"] = v1
            v[f"V2_rel_{lv}"] = v2
            v[f"eps_kk_{lv}"] = kk
            v[f"e1_0_{lv}"] = float(e1[0])
            v[f"nblocks_{lv}"] = float(d[f"nblocks_{lv}"])
            v[f"min_e2_{lv}"] = float(e2.min())
            if v1 > 0.01:
                reasons.append(f"V1 first point vs dft_3d {lv} {100 * v1:.2f}%")
            if v2 > 0.01:
                reasons.append(f"V2 KK {lv} {100 * v2:.2f}%")
        if reasons:
            v.update(excluded=True, reason="; ".join(reasons))
        val.append(v)
        if v["excluded"]:
            continue
        spectra[jid] = {lv: (d[f"E_{lv}"].astype(np.float64), d[f"e2_{lv}"].astype(np.float64)) for lv in "OM"}
        sc = {k: float(d[k]) for k in ("NELECT_O", "NBANDS_O", "volume_O", "NELECT_M", "NBANDS_M", "volume_M")}
        rows.append({"jid": jid, "pop": r["pop"], **sc})
    V = pd.DataFrame(val)
    V.to_csv(os.path.join(WOUT, "validation.csv"), index=False)

    # ------------------------------------------------------------ per-entry quantities
    progress.write("running", 75, "A37-a/c/d per-entry integrals")
    per = []
    ypred = {}
    for row in rows:
        jid = row["jid"]
        tr = t.loc[jid]
        (EO, e2O), (EM, e2M) = spectra[jid]["O"], spectra[jid]["M"]
        Ec = min(EO[-1], EM[-1])
        q = dict(row)
        q.update({k: tr[k] for k in ("formula", "family", "nat", "Eg_O", "Eg_M", "Delta", "eps_O", "eps_M",
                                     "u", "y", "E_P", "hbar_wp_A", "Nv_A", "V")})
        q["E_c"] = Ec
        cum = {}
        for lv, E, e2, Eg in (("O", EO, e2O, tr["Eg_O"]), ("M", EM, e2M, tr["Eg_M"])):
            m = E <= Ec
            Ek, ek = E[m], e2[m]
            F = trapz(Ek * ek, Ek)
            J = trapz(inv_e(Ek, ek), Ek)
            q[f"F_{lv}"] = F
            q[f"I_{lv}"] = 2 / np.pi * J
            q[f"mEm2_{lv}"] = J / F
            q[f"S_A_{lv}"] = F / (np.pi / 2 * tr["hbar_wp_A"] ** 2)
            wp_paw = CONST * np.sqrt(row[f"NELECT_{lv}"] / row[f"volume_{lv}"])
            q[f"hbar_wp_PAW_{lv}"] = wp_paw
            q[f"S_PAW_{lv}"] = F / (np.pi / 2 * wp_paw ** 2)
            cF = cumtrapz(Ek * ek, Ek)
            q[f"F30share_{lv}"] = float(np.interp(30.0, Ek, cF) / F)
            q[f"c_win_{lv}"] = c_factor(E, e2, Eg, 30.0)
            q[f"c_full_{lv}"] = c_factor(E, e2, 0.0, E[-1])
            cK = cumtrapz(inv_e(Ek, ek), Ek)
            cum[lv] = (Ek, cK)
            W = cK / cK[-1]
            for qq in QS:
                q[f"Eq{qq:.2f}_{lv}"] = quantile_energy(Ek, W, qq)
        q["nbands_ratio"] = row["NBANDS_O"] / (row["NELECT_O"] / 2)
        q["lnR"] = np.log(q["F_M"] / q["F_O"])
        q["y_spec"] = np.log(q["I_O"] / q["I_M"])
        q["y_F"] = np.log(q["F_O"] / q["F_M"])
        q["y_E"] = np.log(q["mEm2_O"] / q["mEm2_M"])
        q["decomp_resid"] = q["y_spec"] - q["y_F"] - q["y_E"]
        for qq in QS:
            q[f"dE{qq:.2f}"] = q[f"Eq{qq:.2f}_M"] - q[f"Eq{qq:.2f}_O"]
        # region decomposition of (I_O - I_M), regions relative to Eg_O
        g = tr["Eg_O"]
        edges = [0.0, g + 2.0, g + 8.0, Ec]
        for name, a, b in (("edge", edges[0], edges[1]), ("mid", edges[1], edges[2]), ("high", edges[2], edges[3])):
            a, b = min(a, Ec), min(b, Ec)
            val_ = 0.0
            for lv, sgn in (("O", 1), ("M", -1)):
                Ek, cK = cum[lv]
                val_ += sgn * 2 / np.pi * (np.interp(b, Ek, cK) - np.interp(a, Ek, cK))
            q[f"dI_{name}"] = val_
        q["dI_total"] = q["I_O"] - q["I_M"]
        # A37-b2: exact rigid shift of the full OPT spectrum, real p
        m = EO > 0
        Ep, ep = EO[m], e2O[m]
        I0 = trapz(ep / Ep, Ep)
        D = tr["Delta"]
        logr = np.log(Ep / (Ep + D))
        integ = ep[None, :] / Ep[None, :] * np.exp(P_GRID[:, None] * logr[None, :])  # e2 E^(p-1)/(E+D)^p
        Ip = np.sum(0.5 * (integ[:, 1:] + integ[:, :-1]) * np.diff(Ep)[None, :], axis=1)
        ypred[jid] = np.log(I0 / Ip)
        for k in (1, 2, 3):
            q[f"ypred_L{k}"] = float(ypred[jid][int(round(k * 100))])
            q[f"c_real_L{k}"] = q[f"ypred_L{k}"] / (k * q["u"])
        per.append(q)
    P = pd.DataFrame(per)
    P.to_csv(os.path.join(WOUT, "per_entry.csv"), index=False)
    pd.DataFrame({"p": P_GRID, **{j: ypred[j] for j in P["jid"]}}).to_csv(
        os.path.join(WOUT, "ypred_grid.csv.gz"), index=False, float_format="%.6g")

    L = P[P["pop"] == "P_L"].reset_index(drop=True)
    PL = P[P["pop"] == "placebo"].reset_index(drop=True)
    res = {"plan": "research/AMENDMENT_A37_spectra_plan.md", "B": B}

    # ------------------------------------------------------------ A37-e summary
    res["validation"] = {
        pop: {"sampled": int((V["pop"] == pop).sum()), "excluded": int(((V["pop"] == pop) & V["excluded"]).sum()),
              "analysed": int(((V["pop"] == pop) & ~V["excluded"]).sum()),
              "formulas_analysed": int(V.loc[(V["pop"] == pop) & ~V["excluded"], "formula"].nunique())}
        for pop in ("P_L", "placebo")}
    ok = V[~V["excluded"]]
    for lv in "OM":
        res["validation"][f"V1_gt_0.1pct_{lv}_among_analysed"] = int((ok[f"V1_maxrel_{lv}"] > 0.001).sum())
        res["validation"][f"V2_gt_0.1pct_{lv}_among_analysed"] = int((ok[f"V2_rel_{lv}"] > 0.001).sum())
        res["validation"][f"V1_median_{lv}"] = float(V[f"V1_maxrel_{lv}"].median())
        res["validation"][f"V2_median_{lv}"] = float(V[f"V2_rel_{lv}"].median())
        res["validation"][f"V2_max_analysed_{lv}"] = float(ok[f"V2_rel_{lv}"].max())
        res["validation"][f"n_multiblock_{lv}"] = int((V[f"nblocks_{lv}"] > 1).sum())
        res["validation"][f"n_negative_e2_below_-1e-3_{lv}"] = int((V[f"min_e2_{lv}"] < -1e-3).sum())
    res["validation"]["exclusion_reasons"] = V.loc[V["excluded"], "reason"].value_counts().to_dict()
    res["validation"]["y_spec_minus_y_median_abs"] = float(np.median(np.abs(P["y_spec"] - P["y"])))
    res["validation"]["y_spec_minus_y_max_abs"] = float(np.max(np.abs(P["y_spec"] - P["y"])))

    # representativeness
    t_all = pd.read_csv(TABLE)
    tL = t_all[t_all["pop__P_L"]]
    res["representativeness"] = {c: {"all_P_L_median": float(tL[c].median()), "sample_median": float(L[c].median())}
                                 for c in ("u", "y", "eps_O", "Eg_O", "Delta")}
    pe = ols_origin(L["u"], L["y"])
    boot = boot_ratio_of_sums((L["u"] * L["y"]).values, (L["u"] ** 2).values, L["formula"].values, "A37_peff_sample")
    res["representativeness"]["p_eff_sample"] = ci_dict(pe, boot)
    peff_sample_ci = pct_ci(boot)

    # ------------------------------------------------------------ A37-a f-sum
    progress.write("running", 80, "A37-a f-sum and A37-b exponent")
    a = {}
    for name, D in (("P_L", L), ("placebo", PL)):
        lnR = D["lnR"].values
        a[name] = {
            "n": len(D),
            "mean_lnR": ci_dict(lnR.mean(), boot_ratio_of_sums(lnR, np.ones_like(lnR), D["formula"].values,
                                                               f"A37a_meanlnR_{name}")),
            "median_lnR": ci_dict(np.median(lnR), boot_stat(D, lambda x: np.median(x["lnR"]), f"A37a_medlnR_{name}")),
            "median_R": float(np.median(np.exp(lnR))),
            "R_p10_p90": [float(np.quantile(np.exp(lnR), 0.1)), float(np.quantile(np.exp(lnR), 0.9))],
            "share_abs_lnR_le_0.02": float(np.mean(np.abs(lnR) <= 0.02)),
            "share_abs_lnR_le_0.05": float(np.mean(np.abs(lnR) <= 0.05)),
        }
        for lv in "OM":
            for k in ("S_A", "S_PAW", "F30share"):
                x = D[f"{k}_{lv}"]
                a[name][f"{k}_{lv}"] = {"median": float(x.median()), "p10": float(x.quantile(0.1)),
                                       "p90": float(x.quantile(0.9))}
    for k, col in (("S_PAW_O", "S_PAW_O"), ("lnR", "lnR")):
        for z in ("nat", "nbands_ratio"):
            a["P_L"][f"spearman_{k}_vs_{z}"] = ci_dict(
                sps.spearmanr(L[col], L[z]).statistic,
                boot_stat(L, lambda x, c=col, zz=z: sps.spearmanr(x[c], x[zz]).statistic, f"A37a_rho_{k}_{z}"))
    m = a["P_L"]["mean_lnR"]
    if m["ci_lo"] >= -0.02 and m["ci_hi"] <= 0.02 and a["P_L"]["share_abs_lnR_le_0.05"] >= 0.90:
        a["decision_L2_premise"] = "supported"
    elif m["ci_hi"] < -0.02 or m["ci_lo"] > 0.02:
        a["decision_L2_premise"] = "rejected"
    else:
        a["decision_L2_premise"] = "inconclusive"
    a["truncation_claim_allowed"] = bool(a["P_L"]["S_PAW_O"]["median"] < 0.90)
    res["A37a_fsum"] = a

    # ------------------------------------------------------------ A37-b exponent
    b = {}
    for lv in "OM":
        for w in ("win", "full"):
            x = L[f"c_{w}_{lv}"]
            b[f"c_{w}_{lv}_P_L"] = {"median": float(x.median()), "p10": float(x.quantile(0.1)),
                                    "p90": float(x.quantile(0.9))}
    b["PC2_synthetic"] = PC2
    for w in ("win", "full"):
        xx = (L[f"c_{w}_O"] * L["u"]).values
        yy = L["y"].values
        pc = float(np.sum(xx * yy) / np.sum(xx * xx))
        bt = boot_ratio_of_sums(xx * yy, xx * xx, L["formula"].values, f"A37b1_{w}")
        b[f"b1_p_c_{w}"] = ci_dict(pc, bt)
        lo, hi = pct_ci(bt)
        b[f"b1_p_c_{w}"]["rule"] = rule_k(lo, hi)
    # b2: exact rigid-shift exponent
    Y = np.vstack([ypred[j] for j in L["jid"]])          # N x P
    resid2 = (L["y"].values[:, None] - Y) ** 2
    sse = resid2.sum(0)
    pstar = float(P_GRID[int(np.argmin(sse))])
    ci_, cnt = boot_counts(L["formula"].values, "A37b2_pstar")
    Mg = np.zeros((ci_.G, len(P_GRID)))
    np.add.at(Mg, ci_.inv, resid2)
    bt = P_GRID[np.argmin(cnt @ Mg, axis=1)]
    b["b2_p_star"] = ci_dict(pstar, bt)
    lo, hi = pct_ci(bt)
    b["b2_p_star"]["rule"] = rule_k(lo, hi)
    b["b2_p_star"]["at_grid_edge"] = bool(pstar in (P_GRID[0], P_GRID[-1]))
    pd.DataFrame({"p": P_GRID, "SSE": sse}).to_csv(os.path.join(WOUT, "b2_sse_curve.csv"), index=False)
    y2 = L["ypred_L2"].values
    kap = float(np.sum(y2 * L["y"].values) / np.sum(y2 * y2))
    b["b2_kappa_y_on_ypredL2"] = ci_dict(kap, boot_ratio_of_sums(y2 * L["y"].values, y2 * y2, L["formula"].values,
                                                                 "A37b2_kappa"))
    for k in (1, 2, 3):
        yk = L[f"ypred_L{k}"].values
        b[f"slope_ypred_L{k}_on_u"] = float(np.sum(yk * L["u"].values) / np.sum(L["u"].values ** 2))
    # b3: real-spectra bands
    cr = np.concatenate([L[f"c_real_L{k}"].values for k in (1, 2, 3)])
    c10, c90 = float(np.quantile(cr, 0.1)), float(np.quantile(cr, 0.9))
    bands = {f"L{k}": [k * c10 - 0.1, k * c90 + 0.1] for k in (1, 2, 3)}
    b["b3"] = {"c_real_c10": c10, "c_real_c50": float(np.quantile(cr, 0.5)), "c_real_c90": c90,
               "per_k": {f"L{k}": {"c10": float(L[f"c_real_L{k}"].quantile(0.1)),
                                   "c50": float(L[f"c_real_L{k}"].quantile(0.5)),
                                   "c90": float(L[f"c_real_L{k}"].quantile(0.9))} for k in (1, 2, 3)},
               "bands": bands, "frozen_PC2_L2_band": list(FROZEN_L2),
               "bands_overlap": bool(bands["L1"][1] >= bands["L2"][0] or bands["L2"][1] >= bands["L3"][0]),
               "H1r_paper_P_L": {"ci": [PAPER_H1["lo"], PAPER_H1["hi"]],
                                 "decision": h1_rule(PAPER_H1["lo"], PAPER_H1["hi"], bands["L2"])},
               "H1r_sample": {"ci": list(peff_sample_ci), "decision": h1_rule(*peff_sample_ci, bands["L2"])}}
    res["A37b_exponent"] = b

    # ------------------------------------------------------------ A37-c decomposition
    progress.write("running", 85, "A37-c decomposition and A37-d placebo mechanism")
    c = {}
    for name, D in (("P_L", L), ("placebo", PL)):
        yE, ys, yF = D["y_E"].values, D["y_spec"].values, D["y_F"].values
        bt = boot_ratio_of_sums(yE, ys, D["formula"].values, f"A37c_shareE_{name}")
        sE = float(yE.mean() / ys.mean())
        lo, hi = pct_ci(bt)
        c[name] = {"n": len(D), "mean_y_spec": float(ys.mean()), "mean_y_F": float(yF.mean()),
                   "mean_y_E": float(yE.mean()), "median_y_spec": float(np.median(ys)),
                   "median_y_F": float(np.median(yF)), "median_y_E": float(np.median(yE)),
                   "share_E": {"point": sE, "ci_lo": lo, "ci_hi": hi},
                   "share_F": {"point": 1 - sE, "ci_lo": 1 - hi, "ci_hi": 1 - lo},
                   "max_abs_identity_residual": float(np.max(np.abs(D["decomp_resid"])))}
        lab = []
        if lo >= 0.8:
            lab.append("predominantly a transition-energy effect")
        if (1 - hi > 0 or 1 - lo < 0) and abs(1 - sE) >= 0.2:
            lab.append("oscillator-strength term contributes materially")
        c[name]["label"] = lab or ["no qualitative label (shares reported with CIs)"]
    res["A37c_decomposition"] = c

    # ------------------------------------------------------------ A37-d placebo mechanism
    d = {"shift_function": {}}
    sf_rows = []
    for name, D in (("P_L", L), ("placebo", PL)):
        for qq in QS:
            col = f"dE{qq:.2f}"
            st = ci_dict(D[col].median(), boot_stat(D, lambda x, cc=col: x[cc].median(), f"A37d_{name}_{col}"))
            row = {"pop": name, "q": qq, "median_dE": st["point"], "ci_lo": st["ci_lo"], "ci_hi": st["ci_hi"]}
            if name == "P_L":
                rr = D[col] / D["Delta"]
                st2 = ci_dict(rr.median(), boot_stat(D, lambda x, cc=col: (x[cc] / x["Delta"]).median(),
                                                     f"A37d_{name}_{col}_rel"))
                row.update({"median_dE_over_Delta": st2["point"], "rel_ci_lo": st2["ci_lo"], "rel_ci_hi": st2["ci_hi"]})
            sf_rows.append(row)
        d["shift_function"][name] = {"median_Delta": float(D["Delta"].median())}
    pd.DataFrame(sf_rows).to_csv(os.path.join(WOUT, "shift_function.csv"), index=False)
    for name, D in (("placebo", PL), ("P_L", L)):
        Dd = D.assign(Dedge=D["dE0.10"] - D["dE0.75"], Dgap=D["dE0.10"] - D["Delta"])
        e1 = ci_dict(Dd["Dedge"].median(), boot_stat(Dd, lambda x: x["Dedge"].median(), f"A37d_D_{name}"))
        e2 = ci_dict(Dd["Dgap"].median(), boot_stat(Dd, lambda x: x["Dgap"].median(), f"A37d_Dgap_{name}"))
        d[f"{name}_D_edge_minus_high"] = e1
        d[f"{name}_dE0.10_minus_Delta"] = e2
        d[f"{name}_label"] = ("edge-concentrated" if e1["ci_lo"] > 0 else
                              "high-energy-concentrated" if e1["ci_hi"] < 0 else "not localised")
        d[f"{name}_optical_edge_moves_gap_does_not"] = bool(e2["ci_lo"] > 0) if name == "placebo" else None
        reg = {}
        for rname in ("edge", "mid", "high"):
            bt = boot_ratio_of_sums(D[f"dI_{rname}"].values, D["dI_total"].values, D["formula"].values,
                                    f"A37d_region_{name}_{rname}")
            reg[rname] = ci_dict(D[f"dI_{rname}"].mean() / D["dI_total"].mean(), bt)
        d[f"{name}_region_shares"] = reg
    tr = {}
    for ycol in ("y_spec", "dE0.50"):
        for z, f in (("ln_eps_O", lambda x: np.log(x["eps_O"])), ("Eg_O", lambda x: x["Eg_O"]),
                     ("nat", lambda x: x["nat"])):
            st = ci_dict(sps.spearmanr(PL[ycol], f(PL)).statistic,
                         boot_stat(PL, lambda x, yc=ycol, ff=f: sps.spearmanr(x[yc], ff(x)).statistic,
                                   f"A37d_rho_{ycol}_{z}"))
            st["tracks"] = bool((st["ci_lo"] > 0 or st["ci_hi"] < 0) and abs(st["point"]) >= 0.2)
            tr[f"{ycol}_vs_{z}"] = st
    fam = PL.groupby("family")["y_spec"].apply(list)
    fam = {k: v for k, v in fam.items() if len(v) >= 5}
    tr["kruskal_family"] = {"groups": {k: len(v) for k, v in fam.items()},
                            "medians": {k: float(np.median(v)) for k, v in fam.items()},
                            "p": float(sps.kruskal(*fam.values()).pvalue) if len(fam) >= 2 else None}
    d["tracking_placebo"] = tr
    res["A37d_placebo"] = d
    json.dump(res, open(os.path.join(WOUT, "summary.json"), "w"), indent=1, default=float)
    progress.write("running", 90, "analyses done; figures and LOG next")
    print(json.dumps(res, indent=1, default=float)[:20000])


if __name__ == "__main__":
    main()
