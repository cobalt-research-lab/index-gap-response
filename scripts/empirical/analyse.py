"""A-39 analysis: empirical within-material slope from pressure/temperature derivatives.
Reads results/revision/empirical/data/*.csv; writes results/revision/empirical/{results.json,per_crystal_*.csv,figures/}.
Plan: research/AMENDMENT_A39_empirical_within.md (frozen, see research/FREEZE_HASHES_A39.txt)."""
import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = os.path.join(ROOT, "results/revision/empirical/data")
OUT = os.path.join(ROOT, "results/revision/empirical")
FIG = os.path.join(OUT, "figures"); os.makedirs(FIG, exist_ok=True)
NBOOT, SEED = 4000, 20261204
REF = {"beta_exp": (-1.162, -1.577, -0.800), "beta_MBJ": (-1.027, -1.220, -0.770),
       "beta_B": (-0.926, -0.949, -0.901), "beta_W": (-0.569, -0.593, -0.546)}

def a_eps_pressure(r):
    if r.eps_route == "dn_dP":
        n = r.n; return 2 * n * r.dn_dP_GPa / (n**2 - 1), n**2
    if r.eps_route == "r":           # d ln eps/dP = -r/B ; d ln(eps-1)/dP = eps/(eps-1) * d ln eps/dP
        e = r.eps; return -r.r_dlneps_dlnV * e / ((e - 1) * r.B_GPa), e
    if r.eps_route == "q":           # ZnSe: q11=-1.46, q12=+0.51 (1e-12 Pa^-1 = 1e-3 GPa^-1); dn/dP = (n^3/2)(q11+2q12)
        n = r.n; dn = (n**3 / 2) * (-1.46 + 2 * 0.51) * 1e-3
        return 2 * n * dn / (n**2 - 1), n**2
    raise ValueError(r.eps_route)

def pressure_table(df):
    rows = []
    for _, r in df.iterrows():
        a_e, eps = a_eps_pressure(r)
        a_g = r.dEg_dP_eV_GPa / r.Eg_eV
        a_c = a_e - 1.0 / r.B_GPa
        rows.append(dict(crystal=r.crystal, tier=getattr(r, "tier", "B"), eps=eps, B_GPa=r.B_GPa,
                         a_eps=a_e, a_eps_corr=a_c, a_g=a_g, inv_B=1 / r.B_GPa,
                         ratio_ok=abs(a_g) >= 0.002,
                         beta_raw=a_e / a_g, beta_corr=a_c / a_g))
    return pd.DataFrame(rows)

def varshni_slope(E0, a, b, T=295.0):
    return -a * T * (T + 2 * b) / (T + b) ** 2, (E0 - a * T**2 / (T + b)) if E0 == E0 else np.nan

def temperature_table(df):
    rows = []
    for _, r in df.iterrows():
        n = r.n; a_e = 2 * n * r.dn_dT_K / (n**2 - 1)
        if r.gap_model == "linear":
            dE, Eg = r.dEg_dT_lin, r.Eg300_eV
        else:
            dE, Eg_v = varshni_slope(r.varshni_E0 if r.varshni_E0 == r.varshni_E0 else np.nan, r.varshni_alpha, r.varshni_beta)
            Eg = r.Eg300_eV if r.Eg300_eV == r.Eg300_eV else Eg_v
        a_g = dE / Eg
        aV = r.alpha_V if r.alpha_V == r.alpha_V else (3 * r.alpha_L if r.alpha_L == r.alpha_L else np.nan)
        a_c = a_e + aV
        rows.append(dict(crystal=r.crystal, tier=r.tier, n=n, dEg_dT=dE, Eg=Eg, alpha_V=aV,
                         a_eps=a_e, a_eps_corr=a_c, a_g=a_g, ratio_ok=abs(a_g) >= 2e-5,
                         beta_raw=a_e / a_g, beta_corr=a_c / a_g))
    return pd.DataFrame(rows)

def through_origin(x, y):
    return float(np.sum(x * y) / np.sum(x * x))

def pooled(t, ycol, rng):
    t = t[np.isfinite(t[ycol]) & np.isfinite(t.a_g)]
    x, y = t.a_g.to_numpy(), t[ycol].to_numpy(); n = len(t)
    out = {"N": n, "crystals": list(t.crystal)}
    if n == 0: return out
    out["through_origin"] = through_origin(x, y)
    bcol = "beta_raw" if ycol == "a_eps" else "beta_corr"
    rr = t[t.ratio_ok][bcol].to_numpy()
    out["N_ratio"] = int(len(rr)); out["median_ratio"] = float(np.median(rr)) if len(rr) else None
    bs, bm = [], []
    for _ in range(NBOOT):
        i = rng.integers(0, n, n)
        if np.sum(x[i] ** 2) > 0: bs.append(through_origin(x[i], y[i]))
        if len(rr): bm.append(np.median(rr[rng.integers(0, len(rr), len(rr))]))
    out["through_origin_ci95"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    if bm: out["median_ratio_ci95"] = [float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))]
    loo = [through_origin(np.delete(x, k), np.delete(y, k)) for k in range(n)] if n > 2 else []
    if loo: out["loo_range"] = [float(min(loo)), float(max(loo))]
    return out

def decide(p):
    if p.get("N", 0) < 5: return "N<5: descriptive only"
    L, U = p["through_origin_ci95"]
    if L > -0.800: s = "weaker than beta_exp (CI wholly above -0.800)"
    elif L > -1.162: s = "less negative than beta_exp point estimate; intervals overlap"
    elif U < -1.577: s = "stronger than beta_exp"
    else: s = "not distinguishable from beta_exp"
    s += "; vs beta_B: " + ("weaker (L > -0.901)" if L > -0.901 else "not weaker")
    s += "; beta_W=-0.569 " + ("inside CI" if L <= -0.569 <= U else "outside CI")
    return s

def diff_vs(p, key):
    b, l, u = REF[key]; se_r = (u - l) / 3.92
    L, U = p["through_origin_ci95"]; se_p = (U - L) / 3.92
    d = p["through_origin"] - b; se = np.hypot(se_p, se_r)
    return [float(d), float(d - 1.96 * se), float(d + 1.96 * se)]

def main():
    rng = np.random.default_rng(SEED)
    P = pd.read_csv(os.path.join(D, "pressure_crystals.csv"))
    T = pd.read_csv(os.path.join(D, "temperature_crystals.csv"))
    S = pd.read_csv(os.path.join(D, "pressure_sensitivity_rows.csv"))
    tp, tt = pressure_table(P), temperature_table(T)
    tp.to_csv(os.path.join(OUT, "per_crystal_pressure.csv"), index=False)
    tt.to_csv(os.path.join(OUT, "per_crystal_temperature.csv"), index=False)
    res = {"plan": "research/AMENDMENT_A39_empirical_within.md", "seed": SEED, "n_boot": NBOOT, "reference": REF}
    res["pressure_raw"] = pooled(tp, "a_eps", rng)
    res["pressure_corr"] = pooled(tp, "a_eps_corr", rng)
    res["temperature_raw"] = pooled(tt, "a_eps", rng)
    res["temperature_corr"] = pooled(tt, "a_eps_corr", rng)
    for k in ["pressure_raw", "pressure_corr", "temperature_raw", "temperature_corr"]:
        res[k]["decision"] = decide(res[k])
        if "through_origin_ci95" in res[k]:
            res[k]["diff_vs_beta_exp_approx"] = diff_vs(res[k], "beta_exp")
            res[k]["diff_vs_beta_B_approx"] = diff_vs(res[k], "beta_B")
    # sensitivities (pressure)
    sens = {}
    direct = tp[~tp.crystal.isin(["Si", "Ge", "diamond"])]
    sens["S_direct_gap_only (drop Si, Ge, diamond)"] = {k: pooled(direct, c, rng) for k, c in [("raw", "a_eps"), ("corr", "a_eps_corr")]}
    Pd = P.copy()
    ge = S[S.variant.str.startswith("S_dir")].iloc[0]
    for c in ["dEg_dP_eV_GPa", "Eg_eV"]: Pd.loc[Pd.crystal == "Ge", c] = ge[c]
    Pd = Pd[~Pd.crystal.isin(["Si", "diamond"])]
    tdir = pressure_table(Pd)
    sens["S_dir (Ge direct E0; Si, diamond dropped: no direct-gap coefficient)"] = {k: pooled(tdir, c, rng) for k, c in [("raw", "a_eps"), ("corr", "a_eps_corr")]}
    Pc = P.copy(); si = S[S.variant == "S_alt_Cardona"].iloc[0]
    Pc.loc[Pc.crystal == "Si", ["eps_route", "n", "dn_dP_GPa"]] = ["dn_dP", si.n, si.dn_dP_GPa]
    tc = pressure_table(Pc)
    sens["S_Si_Cardona1959"] = {k: pooled(tc, c, rng) for k, c in [("raw", "a_eps"), ("corr", "a_eps_corr")]}
    sens["S_no_polar_IR_ZnSe"] = {k: pooled(tp[tp.crystal != "ZnSe"], c, rng) for k, c in [("raw", "a_eps"), ("corr", "a_eps_corr")]}
    res["pressure_sensitivity"] = sens
    res["pressure_per_crystal_Penn_gap"] = {r.crystal: {"dlnEP_dP": -r.a_eps_corr / 2, "dlnEg_dP": r.a_g,
                                            "ratio_dlnEP_over_dlnEg": (-r.a_eps_corr / 2) / r.a_g} for r in tp.itertuples()}
    with open(os.path.join(OUT, "results.json"), "w") as f: json.dump(res, f, indent=1, default=float)
    # figures
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for a, t, ttl, unit in [(ax[0], tp, "Pressure", "GPa$^{-1}$"), (ax[1], tt, "Temperature", "K$^{-1}$")]:
        a.scatter(t.a_g, t.a_eps, marker="o", label="raw  d ln(ε−1)")
        a.scatter(t.a_g, t.a_eps_corr, marker="s", label="density-corrected")
        for r in t.itertuples():
            a.annotate(r.crystal, (r.a_g, r.a_eps_corr), fontsize=7, xytext=(3, 3), textcoords="offset points")
        xs = np.linspace(min(0, t.a_g.min()) * 1.1, t.a_g.max() * 1.1, 10)
        for key, ls in [("beta_exp", "--"), ("beta_W", ":")]:
            a.plot(xs, REF[key][0] * xs, ls, color="grey", lw=1, label=f"{key} = {REF[key][0]}")
        a.axhline(0, color="k", lw=0.5); a.axvline(0, color="k", lw=0.5)
        a.set_xlabel(f"d ln E_g / d{ttl[0]}  ({unit})"); a.set_ylabel(f"d ln(ε∞−1) / d{ttl[0]}  ({unit})")
        a.set_title(f"{ttl}: within-material response"); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "figE1_within_slopes.png"), dpi=200); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 3.6))
    labels, vals = [], []
    for k in ["pressure_raw", "pressure_corr", "temperature_raw", "temperature_corr"]:
        p = res[k]; labels.append(f"{k} (N={p['N']})"); vals.append((p["through_origin"], *p["through_origin_ci95"]))
    for k in ["beta_exp", "beta_MBJ", "beta_B", "beta_W"]:
        labels.append(k); vals.append(REF[k])
    for i, (m, l, u) in enumerate(vals):
        ax.errorbar(m, i, xerr=[[m - l], [u - m]], fmt="o", capsize=3)
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=7); ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("slope of ln(ε∞−1) on ln E_g (95% CI)"); fig.tight_layout()
    fig.savefig(os.path.join(FIG, "figE2_slope_comparison.png"), dpi=200); plt.close(fig)
    print(json.dumps({k: res[k] for k in ["pressure_raw", "pressure_corr", "temperature_raw", "temperature_corr"]}, indent=1, default=float))
    print(tp.round(5).to_string()); print(tt.round(6).to_string())
    print(json.dumps(sens, indent=0, default=float)[:3000])

if __name__ == "__main__":
    main()
