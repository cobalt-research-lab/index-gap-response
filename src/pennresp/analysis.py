"""Confirmatory analyses H1-H5, controls NC1-NC3 and sensitivity S1-S13 (SAP v1.0 + research/AMENDMENTS.md)."""
import numpy as np
import pandas as pd
from scipy import stats as sps

from . import physics
from .constants import MEANINGFUL_DELTA, MEANINGFUL_DP, MEANINGFUL_RHO, N_BOOT, N_PERM
from .stats import (ClusterIndex, boot_p_greater, boot_p_less, boot_p_two_sided, bootstrap_ols_origin,
                    cooks_distance_origin, huber_origin, ols_intercept, ols_origin, ols_origin_cov,
                    ols_origin_r2_uncentred, pct_ci, rng_for, theil_sen_origin)


# ------------------------------------------------------------------ helpers
def slope_with_ci(d, name, ucol="u", ycol="y", B=N_BOOT):
    d = d[np.isfinite(d[ucol]) & np.isfinite(d[ycol])]
    if len(d) < 3:
        return {"analysis": name, "n": len(d), "n_formulas": d["formula"].nunique(), "p_hat": np.nan,
                "ci_lo": np.nan, "ci_hi": np.nan}
    p = ols_origin(d[ucol], d[ycol])
    boot = bootstrap_ols_origin(d[ucol].values, d[ycol].values, d["formula"].values, B, rng_for(name))
    lo, hi = pct_ci(boot)
    return {"analysis": name, "n": len(d), "n_formulas": d["formula"].nunique(), "p_hat": p, "ci_lo": lo,
            "ci_hi": hi, "boot_se": float(np.std(boot, ddof=1))}


def band_relation(lo, hi, bands):
    """Describe where an interval [lo, hi] lies relative to each band."""
    rel = {}
    for k, (a, b) in bands.items():
        if lo >= a and hi <= b:
            rel[k] = "inside"
        elif hi < a:
            rel[k] = "below"
        elif lo > b:
            rel[k] = "above"
        else:
            rel[k] = "overlaps"
    return rel


def decide_h1(lo, hi, bands):
    rel = band_relation(lo, hi, bands)
    if rel["L2"] == "inside":
        return "supported", rel
    if rel["L2"] in ("below", "above"):
        return f"rejected (CI entirely {rel['L2']} the calibrated L2 band)", rel
    return "inconclusive (CI overlaps the L2 band edge)", rel


# ------------------------------------------------------------------ H1
def h1(dL, bands):
    res = slope_with_ci(dL, "H1_P_L")
    dec, rel = decide_h1(res["ci_lo"], res["ci_hi"], bands)
    res.update({"decision": dec, "band_relation": rel})
    u, y = dL["u"].values, dL["y"].values
    a, b, _ = ols_intercept(u, y)
    res["with_intercept_a"] = a
    res["with_intercept_slope"] = b
    res["intercept_flag_abs_gt_0.02"] = bool(abs(a) > 0.02)
    res["r2_uncentred"] = ols_origin_r2_uncentred(u, y)
    resid = y - res["p_hat"] * u
    res["spearman_resid_vs_u"] = float(sps.spearmanr(resid, u).statistic)
    res["spearman_resid_vs_EgO_over_EP"] = float(sps.spearmanr(resid, dL["EgO_over_EP"]).statistic)
    cd = cooks_distance_origin(u, y)
    res["n_cooks_gt_4_over_n"] = int(np.sum(cd > 4 / len(u)))
    res["theil_sen_origin"] = theil_sen_origin(u, y)
    res["huber_origin"] = huber_origin(u, y)
    infl = dL.assign(cooks_d=cd, resid=resid).loc[cd > 4 / len(u),
                                                   ["jid", "formula", "u", "y", "resid", "cooks_d"]]
    return res, infl.sort_values("cooks_d", ascending=False), resid


# ------------------------------------------------------------------ H2-H4 (joint P_all bootstrap)
def _h2_stats(d):
    dY, dX = -d["y"].values, d["dX"].values
    bw = float(np.sum(dY * dX) / np.sum(dX * dX))
    a, bb, _ = ols_intercept(d["X_M"].values, d["Y_M"].values)
    return bw, a, bb


def _h3_stats(d, a, bb):
    s = d[d["Delta"] >= 0.3]
    r = s["Y_M"].values - (a + bb * s["X_M"].values)
    bcoef = -s["y"].values / s["dX"].values
    rho = float(sps.spearmanr(r, bcoef).statistic)
    rho_wp = float(sps.spearmanr(r, np.log(s["hbar_wp_A"].values)).statistic)
    return rho, rho_wp, r, bcoef, s


def _h4_stats(d):
    L = d[d["pop_L"]]
    F = d[d["pop_F"]]
    pL = ols_origin(L["u"], L["y"])
    pFA = ols_origin(F["u"], F["y"])
    pFB = ols_origin(F["u_B"], F["y"])
    return pL, pFA, pFB


def h2_h3_h4(d_all, B=N_BOOT):
    """d_all = P_all rows with boolean columns pop_L, pop_F."""
    bw, a, bb = _h2_stats(d_all)
    rho, rho_wp, r, bcoef, s = _h3_stats(d_all, a, bb)
    pL, pFA, pFB = _h4_stats(d_all)
    # Penn decomposition of beta_B at M level (A-04)
    X = d_all["X_M"].values
    _, b_wp, _ = ols_intercept(X, np.log(d_all["hbar_wp_A"].values))
    _, b_ep, _ = ols_intercept(X, np.log(d_all["E_P_M"].values))
    point = {"beta_W": bw, "beta_B": bb, "alpha_B": a, "delta": bw - bb, "rho_r_b": rho, "rho_r_lnwp": rho_wp,
             "p_L": pL, "p_FA": pFA, "p_FB": pFB, "d_L_minus_FA": pL - pFA, "d_FB_minus_L": pFB - pL,
             "penn_2b_lnwp": 2 * b_wp, "penn_minus2b_lnEP": -2 * b_ep}
    ci = ClusterIndex(d_all["formula"].values)
    rng = rng_for("H2_H3_H4_joint")
    keys = list(point.keys())
    boot = np.full((B, len(keys)), np.nan)
    for i in range(B):
        idx = ci.draw(rng)
        dd = d_all.iloc[idx]
        bw_, a_, bb_ = _h2_stats(dd)
        rho_, rhowp_, *_ = _h3_stats(dd, a_, bb_)
        pL_, pFA_, pFB_ = _h4_stats(dd)
        _, bwp_, _ = ols_intercept(dd["X_M"].values, np.log(dd["hbar_wp_A"].values))
        _, bep_, _ = ols_intercept(dd["X_M"].values, np.log(dd["E_P_M"].values))
        boot[i] = [bw_, bb_, a_, bw_ - bb_, rho_, rhowp_, pL_, pFA_, pFB_, pL_ - pFA_, pFB_ - pL_, 2 * bwp_, -2 * bep_]
    bdf = pd.DataFrame(boot, columns=keys)
    out = {"point": point, "n_P_all": len(d_all), "n_formulas_P_all": d_all["formula"].nunique(),
           "n_H3": len(s), "n_formulas_H3": s["formula"].nunique(),
           "n_P_L": int(d_all["pop_L"].sum()), "n_P_F": int(d_all["pop_F"].sum()),
           "n_formulas_P_F": d_all.loc[d_all["pop_F"], "formula"].nunique()}
    out["ci95"] = {k: pct_ci(bdf[k]) for k in keys}
    out["ci90_delta"] = pct_ci(bdf["delta"], 0.90)
    out["p_H2_two_sided"] = boot_p_two_sided(bdf["delta"])
    out["p_H3_one_sided_less"] = boot_p_less(bdf["rho_r_b"])
    p1 = boot_p_greater(bdf["d_L_minus_FA"])
    p2 = boot_p_greater(bdf["d_FB_minus_L"])
    out["p_H4_IUT"] = max(p1, p2)
    out["p_H4_parts"] = (p1, p2)
    h3_table = s.assign(r=r, b=bcoef)[["jid", "formula", "family", "Delta", "Eg_O", "Eg_M", "y", "r", "b",
                                        "hbar_wp_A", "E_P", "EgO_over_EP"]]
    return out, bdf, h3_table


def decide_h2(out):
    lo, hi = out["ci95"]["delta"]
    lo90, hi90 = out["ci90_delta"]
    d = out["point"]["delta"]
    if -MEANINGFUL_DELTA < lo90 and hi90 < MEANINGFUL_DELTA:
        return "not supported (equivalence: 90% CI of delta within +/-0.15)"
    if (lo > 0 or hi < 0) and abs(d) >= MEANINGFUL_DELTA:
        return "supported (CI excludes 0 and |delta| >= 0.15)"
    if lo > 0 or hi < 0:
        return "inconclusive (CI excludes 0 but |delta| < 0.15)"
    return "inconclusive (CI includes 0, equivalence not shown)"


def decide_h3(out):
    lo, hi = out["ci95"]["rho_r_b"]
    rho = out["point"]["rho_r_b"]
    if rho <= -MEANINGFUL_RHO and hi < 0:
        return "supported"
    if lo > -0.1:
        return "rejected (95% CI lower bound > -0.1)"
    return "inconclusive"


def decide_h4(out):
    pt = out["point"]
    a = out["ci95"]["d_L_minus_FA"]
    b = out["ci95"]["d_FB_minus_L"]
    if pt["p_FA"] < pt["p_L"] < pt["p_FB"] and a[0] > 0 and b[0] > 0:
        return "supported"
    return "rejected (a bracket-difference CI includes values <= 0)"


def implied_D(dF, pL):
    """Scale s^2 on hbar*w_p (convention A) in P_F that makes p_F = p_L (descriptive)."""
    from scipy.optimize import brentq

    def f(s):
        ep = physics.penn_gap(dF["hbar_wp_A"].values * s, dF["eps_O"].values)
        u = physics.response_u(dF["Delta"].values, ep)
        return ols_origin(u, dF["y"].values) - pL
    try:
        s = brentq(f, 0.3, 5.0)
        return float(s ** 2)
    except ValueError:
        return float("nan")


# ------------------------------------------------------------------ controls
def nc1(d, name, B=N_PERM):
    """Permutation of MBJ partners within OPT-gap decile x anion family strata."""
    d = d.copy()
    d["dec"] = pd.qcut(d["Eg_O"], 10, labels=False, duplicates="drop")
    strata = d.groupby(["dec", "family"]).indices
    real_p = ols_origin(d["u"], d["y"])
    real_r2 = ols_origin_r2_uncentred(d["u"].values, d["y"].values)
    rng = rng_for("NC1_" + name)
    epsM, egM = d["eps_M"].values, d["Eg_M"].values
    epsO, egO, ep = d["eps_O"].values, d["Eg_O"].values, d["E_P"].values
    ps, r2s, ndrop = [], [], []
    for _ in range(B):
        perm = np.arange(len(d))
        for idx in strata.values():
            perm[idx] = rng.permutation(idx)
        dl = egM[perm] - egO
        arg = 1 + dl / ep
        ok = arg > 0
        u = np.log(arg[ok])
        y = np.log((epsO[ok] - 1) / (epsM[perm][ok] - 1))
        ps.append(ols_origin(u, y))
        r2s.append(ols_origin_r2_uncentred(u, y))
        ndrop.append(int((~ok).sum()))
    ps, r2s = np.array(ps), np.array(r2s)
    q99 = float(np.quantile(r2s, 0.99))
    return {"population": name, "n": len(d), "n_strata": len(strata), "real_p": real_p, "real_R2": real_r2,
            "perm_R2_q99": q99, "perm_R2_median": float(np.median(r2s)), "perm_p_median": float(np.median(ps)),
            "perm_p_q01": float(np.quantile(ps, 0.01)), "perm_p_q99": float(np.quantile(ps, 0.99)),
            "mean_dropped_pairs": float(np.mean(ndrop)), "pass": bool(real_r2 > q99)}, pd.DataFrame(
        {"perm_p": ps, "perm_R2": r2s, "dropped": ndrop})


def nc2(dP, B=N_BOOT):
    ay = np.abs(dP["y"].values)
    med = float(np.median(ay))
    ci = ClusterIndex(dP["formula"].values)
    rng = rng_for("NC2_placebo")
    boot = np.array([np.median(ay[ci.draw(rng)]) for _ in range(B)])
    lo, hi = pct_ci(boot)
    return {"n": len(dP), "n_formulas": dP["formula"].nunique(), "median_abs_y": med, "ci_lo": lo, "ci_hi": hi,
            "median_y": float(np.median(dP["y"])), "pass": bool(med < 0.02)}


def nc3(d_all):
    s = d_all[d_all["Delta"] >= 0.3]
    share = float(np.mean(s["y"] > 0))
    return {"n": len(s), "share_y_pos": share, "pass": bool(share > 0.9)}


# ------------------------------------------------------------------ H5 + baselines
def h5(d_all, exp, pL_hat, bands, B=N_BOOT):
    """exp: one row per matched jid with eps_exp, Eg_ref_V2 (MBJ), Eg_ref_V1 (Matbench, may be NaN)."""
    e = exp.copy()
    e["y_exp"] = np.log((e["eps_O"] - 1) / (e["eps_exp"] - 1))
    e["u_V2"] = np.log1p((e["Eg_M"] - e["Eg_O"]) / e["E_P"])
    with np.errstate(invalid="ignore"):
        e["u_V1"] = np.log(1 + (e["Eg_V1"] - e["Eg_O"]) / e["E_P"])
    v1 = e[np.isfinite(e["u_V1"])]
    pt = {"p_all": ols_origin(d_all["u"], d_all["y"]), "p_exp_V2": ols_origin(e["u_V2"], e["y_exp"]),
          "p_exp_V1": ols_origin(v1["u_V1"], v1["y_exp"]) if len(v1) >= 3 else np.nan,
          "p_eff_MBJ_on_Pexp": ols_origin(e["u"], e["y"])}
    pt["diff_V2"] = pt["p_all"] - pt["p_exp_V2"]
    pt["diff_V1"] = pt["p_all"] - pt["p_exp_V1"]
    pt["ratio_pL_over_pexpV2"] = pL_hat / pt["p_exp_V2"]
    ci = ClusterIndex(d_all["formula"].values)
    rng = rng_for("H5_joint")
    keys = list(pt.keys())
    boot = np.full((B, len(keys)), np.nan)
    eV2 = {f: g for f, g in e.groupby("formula")}
    for i in range(B):
        idx, pick = ci.draw(rng, return_picks=True)
        dd = d_all.iloc[idx]
        parts = [eV2[f] for f in ci.labels[pick] if f in eV2]
        ee = pd.concat(parts) if parts else e.iloc[:0]
        pa = ols_origin(dd["u"], dd["y"])
        p2 = ols_origin(ee["u_V2"], ee["y_exp"]) if len(ee) >= 3 else np.nan
        e1 = ee[np.isfinite(ee["u_V1"])]
        p1 = ols_origin(e1["u_V1"], e1["y_exp"]) if len(e1) >= 3 else np.nan
        pm = ols_origin(ee["u"], ee["y"]) if len(ee) >= 3 else np.nan
        # AMENDMENTS A-25 (bug fix): p_L is re-estimated in the same joint resample (A-05) so that the ratio CI
        # carries the uncertainty of the numerator; v1.1 held p_L fixed at its point estimate. Uses no extra draws.
        dL_ = dd[dd["is_light"].astype(bool)] if "is_light" in dd.columns else None
        pL_b = ols_origin(dL_["u"], dL_["y"]) if dL_ is not None and len(dL_) >= 3 else pL_hat
        boot[i] = [pa, p2, p1, pm, pa - p2, pa - p1, pL_b / p2 if p2 else np.nan]
    bdf = pd.DataFrame(boot, columns=keys)
    out = {"point": pt, "n_exp": len(e), "n_formulas_exp": e["formula"].nunique(), "n_V1": len(v1),
           "n_formulas_V1": v1["formula"].nunique()}
    out["ci95"] = {k: pct_ci(bdf[k]) for k in keys}
    out["p_H5_one_sided"] = boot_p_greater(bdf["diff_V2"])
    out["p_H5_V1_one_sided"] = boot_p_greater(bdf["diff_V1"])
    out["band_relation_p_exp_V2"] = band_relation(*out["ci95"]["p_exp_V2"], bands)
    return out, bdf, e


def decide_h5(out, bands):
    lo, hi = out["ci95"]["diff_V2"]
    plo, phi = out["ci95"]["p_exp_V2"]
    L1lo, L1hi = bands["L1"]
    cond_b = (phi >= L1lo and plo <= L1hi) or phi < L1lo
    if lo > 0 and cond_b:
        return "supported"
    if lo <= 0:
        return "rejected (CI of p_eff - p_exp includes 0)"
    return "not supported (difference > 0 but p_exp CI lies above the L1 band)"


def baselines(e, pL_hat, B=N_BOOT):
    """MdARE of n for predictors B1-B6 of eps_exp; paired cluster-bootstrap differences vs B2."""
    d = e.copy()
    n_exp = np.sqrt(d["eps_exp"].values)
    Eref = d["Eg_M"].values
    D = Eref - d["Eg_O"].values
    preds = {
        "B1_raw_OPT": np.sqrt(d["eps_O"].values),
        "B2_raw_MBJ": np.sqrt(d["eps_M"].values),
        "B3_OPT_penn_pL": np.sqrt(physics.apply_penn_law(d["eps_O"].values, D, d["E_P"].values, pL_hat)),
        "B4_OPT_penn_p2": np.sqrt(physics.apply_penn_law(d["eps_O"].values, D, d["E_P"].values, 2.0)),
        "B5_OPT_penn_p1": np.sqrt(physics.apply_penn_law(d["eps_O"].values, D, d["E_P"].values, 1.0)),
        "B6_Moss_95eV": (95.0 / Eref) ** 0.25,
    }
    are = {k: np.abs(v - n_exp) / n_exp for k, v in preds.items()}
    names = list(preds.keys())
    point = {k: float(np.median(v)) * 100 for k, v in are.items()}
    ci = ClusterIndex(d["formula"].values)
    rng = rng_for("baselines_MdARE")
    boot = np.zeros((B, len(names)))
    for i in range(B):
        idx = ci.draw(rng)
        boot[i] = [np.median(are[k][idx]) * 100 for k in names]
    bdf = pd.DataFrame(boot, columns=names)
    rows = []
    for k in names:
        diff = bdf[k] - bdf["B2_raw_MBJ"]
        rows.append({"baseline": k, "n": len(d), "MdARE_pct": point[k], "ci_lo": pct_ci(bdf[k])[0],
                     "ci_hi": pct_ci(bdf[k])[1], "diff_vs_B2_pp": point[k] - point["B2_raw_MBJ"],
                     "diff_ci_lo": pct_ci(diff)[0], "diff_ci_hi": pct_ci(diff)[1]})
    pred_df = d[["jid", "formula", "eps_exp"]].copy()
    for k, v in preds.items():
        pred_df["n_" + k] = v
    pred_df["n_exp"] = n_exp
    return pd.DataFrame(rows), pred_df


# ------------------------------------------------------------------ sensitivity
def sensitivity(df, pops, bands, exp_jids):
    rows = []
    P_all, P_L = df[pops["P_all"]], df[pops["P_L"]]

    def add(name, d, ucol="u", ycol="y", pop=""):
        r = slope_with_ci(d, name, ucol, ycol)
        r["population"] = pop
        rows.append(r)

    add("main_P_L", P_L, pop="P_L")
    add("main_P_all", P_all, pop="P_all")
    # S1 per-component
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        st = []
        for c in "xyz":
            t = base[["formula"]].copy()
            ep = physics.penn_gap(base["hbar_wp_A"], base[f"eps_O_{c}"])
            t["u"] = physics.response_u(base["Delta"], ep)
            t["y"] = physics.response_y(base[f"eps_O_{c}"], base[f"eps_M_{c}"])
            st.append(t)
        add(f"S1_per_component_{nm}", pd.concat(st, ignore_index=True), pop=nm + " x 3 components")
    add("S2_drop_intercalated_P_L", P_L[P_L["dim_class"] != "intercalated ion"], pop="P_L")
    add("S2_drop_intercalated_P_all", P_all[P_all["dim_class"] != "intercalated ion"], pop="P_all")
    add("S3_add_2Dbulk_P_L", df[pops["P_L_S3"]], pop="P_L+2D")
    add("S3_add_2Dbulk_P_all", df[pops["P_all_S3"]], pop="P_all+2D")
    add("S4_ICSD_P_L", P_L[P_L["icsd"]], pop="P_L")
    add("S4_ICSD_P_all", P_all[P_all["icsd"]], pop="P_all")
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        one = base.sort_values("E_form").groupby("formula", as_index=False).head(1)
        add(f"S5_one_per_formula_{nm}", one, pop=nm)
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        add(f"S6_Delta_ge_0.2_{nm}", base[base["Delta"] >= 0.2], pop=nm)
        add(f"S6_Delta_ge_0.5_{nm}", base[base["Delta"] >= 0.5], pop=nm)
        add(f"S6_EgO_ge_0.5_{nm}", base[base["Eg_O"] >= 0.5], pop=nm)
        add(f"S6_EgO_ge_1.0_{nm}", base[base["Eg_O"] >= 1.0], pop=nm)
    # S7 local fields
    s7rows = []
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        dd = base[base["eps_DFPT"].notna() & (base["eps_DFPT"] > 1)].copy()
        add(f"S7_DFPT_subset_IPA_{nm}", dd, pop=nm + " DFPT")
        dd["u_dfpt"] = physics.response_u(dd["Delta"], physics.penn_gap(dd["hbar_wp_A"], dd["eps_DFPT"]))
        add(f"S7_EP_from_DFPT_{nm}", dd, ucol="u_dfpt", pop=nm + " DFPT")
        z = np.log(dd["eps_DFPT"] / dd["eps_O"]).values
        p, g = ols_origin_cov(dd["u"].values, z, dd["y"].values)
        ci = ClusterIndex(dd["formula"].values)
        rng = rng_for("S7_cov_" + nm)
        bs = []
        uu, yy = dd["u"].values, dd["y"].values
        for _ in range(N_BOOT):
            idx = ci.draw(rng)
            bs.append(ols_origin_cov(uu[idx], z[idx], yy[idx]))
        bs = np.array(bs)
        rows.append({"analysis": f"S7_covariate_lnDFPT_over_IPA_{nm}", "population": nm + " DFPT", "n": len(dd),
                     "n_formulas": dd["formula"].nunique(), "p_hat": p, "ci_lo": pct_ci(bs[:, 0])[0],
                     "ci_hi": pct_ci(bs[:, 0])[1], "gamma": g, "gamma_ci_lo": pct_ci(bs[:, 1])[0],
                     "gamma_ci_hi": pct_ci(bs[:, 1])[1],
                     "median_ratio_DFPT_over_IPA": float(np.median(dd["eps_DFPT"] / dd["eps_O"]))})
    # S8 robust estimators
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        for est, fn in (("TheilSen", theil_sen_origin), ("Huber", huber_origin)):
            ci = ClusterIndex(base["formula"].values)
            rng = rng_for(f"S8_{est}_{nm}")
            uu, yy = base["u"].values, base["y"].values
            bs = np.array([fn(uu[i], yy[i]) for i in (ci.draw(rng) for _ in range(N_BOOT))])
            rows.append({"analysis": f"S8_{est}_{nm}", "population": nm, "n": len(base),
                         "n_formulas": base["formula"].nunique(), "p_hat": fn(uu, yy), "ci_lo": pct_ci(bs)[0],
                         "ci_hi": pct_ci(bs)[1]})
    add("S9_drop_K_Ca_P_L", P_L[~P_L["has_K_Ca"]], pop="P_L")
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        add(f"S10_eps_le_20_{nm}", base[(base["eps_O"] <= 20) & (base["eps_M"] <= 20)], pop=nm)
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        for fam in sorted(base["family"].unique()):
            add(f"S11_leave_out_{fam}_{nm}", base[base["family"] != fam], pop=nm)
    # S13 with intercept
    for nm, base in (("P_L", P_L), ("P_all", P_all)):
        uu, yy = base["u"].values, base["y"].values
        a, b, _ = ols_intercept(uu, yy)
        ci = ClusterIndex(base["formula"].values)
        rng = rng_for("S13_" + nm)
        bs = np.array([ols_intercept(uu[i], yy[i])[:2] for i in (ci.draw(rng) for _ in range(N_BOOT))])
        rows.append({"analysis": f"S13_with_intercept_{nm}", "population": nm, "n": len(base),
                     "n_formulas": base["formula"].nunique(), "p_hat": b, "ci_lo": pct_ci(bs[:, 1])[0],
                     "ci_hi": pct_ci(bs[:, 1])[1], "intercept": a, "intercept_ci_lo": pct_ci(bs[:, 0])[0],
                     "intercept_ci_hi": pct_ci(bs[:, 0])[1]})
    # validation overlap check: H1 without P_exp jids
    add("V_H1_without_Pexp_jids_P_L", P_L[~P_L["jid"].isin(exp_jids)], pop="P_L")
    add("V_without_Pexp_jids_P_all", P_all[~P_all["jid"].isin(exp_jids)], pop="P_all")
    # descriptive subsets
    add("desc_P_TM", df[pops["P_TM"]], pop="P_TM")
    add("desc_P_F_convA", df[pops["P_F"]], pop="P_F")
    add("desc_P_F_convB", df[pops["P_F"]], ucol="u_B", pop="P_F")
    for fam in sorted(P_all["family"].unique()):
        add(f"desc_family_{fam}_P_all", P_all[P_all["family"] == fam], pop="P_all")
    out = pd.DataFrame(rows)
    rel = out.apply(lambda r: band_relation(r["ci_lo"], r["ci_hi"], bands)["L2"]
                    if np.isfinite(r["ci_lo"]) else "", axis=1)
    out["L2_relation"] = rel
    return out


def heterogeneity(df, pops):
    rows = []
    for nm in ("P_L", "P_all"):
        base = df[pops[nm]].copy()
        base["q"] = pd.qcut(base["EgO_over_EP"], 5, labels=False)
        for q in range(5):
            s = base[base["q"] == q]
            r = slope_with_ci(s, f"S12_quintile{q + 1}_EgO_over_EP_{nm}")
            r.update({"population": nm, "group_type": "EgO/E_P quintile", "group": q + 1,
                      "EgO_over_EP_median": float(s["EgO_over_EP"].median()),
                      "EgO_over_EP_range": f"{s['EgO_over_EP'].min():.3f}-{s['EgO_over_EP'].max():.3f}"})
            rows.append(r)
        if nm == "P_all":
            for fam in sorted(base["family"].unique()):
                r = slope_with_ci(base[base["family"] == fam], f"S12_family_{fam}_{nm}")
                r.update({"population": nm, "group_type": "family", "group": fam})
                rows.append(r)
            for cs in sorted(base["crystal_system"].unique()):
                r = slope_with_ci(base[base["crystal_system"] == cs], f"S12_crys_{cs}_{nm}")
                r.update({"population": nm, "group_type": "crystal_system", "group": cs})
                rows.append(r)
    # quintile trend: Q1 - Q5 slope difference, bootstrap (descriptive)
    trend = {}
    for nm in ("P_L", "P_all"):
        base = df[pops[nm]].copy()
        base["q"] = pd.qcut(base["EgO_over_EP"], 5, labels=False)
        ci = ClusterIndex(base["formula"].values)
        rng = rng_for("S12_trend_" + nm)
        u, y, q = base["u"].values, base["y"].values, base["q"].values

        def stat(idx):
            uu, yy, qq = u[idx], y[idx], q[idx]
            return ols_origin(uu[qq == 4], yy[qq == 4]) - ols_origin(uu[qq == 0], yy[qq == 0])
        bs = np.array([stat(ci.draw(rng)) for _ in range(N_BOOT)])
        pt = stat(np.arange(len(base)))
        trend[nm] = {"Q5_minus_Q1": pt, "ci": pct_ci(bs)}
    return pd.DataFrame(rows), trend
