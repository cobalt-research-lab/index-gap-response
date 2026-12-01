"""POST-HOC robustness analyses requested by reviewers (v1.2; AMENDMENTS A-26..A-32). Exploratory only: nothing here
changes a pre-specified decision. Simulation outputs of (d) are SYNTHETIC (labelled in every file).

(a) with-intercept first-difference beta_W and delta, with the between fit at the MBJ and at the OPT level
(b) with-intercept fits y = a + p u by quintile of E_g,O/E_P (P_L, P_all)
(c) H1 restricted to dimensionality "3D-bulk" (through the origin and with an intercept)
(d) simulation of the shared-input bias of rho(r, b): null model without coupling + observed noise scale (SYNTHETIC)
(e) H1 and H2 after excluding y > 1 and TB-mBJ gaps > 12 eV
(f) characterisation of the placebo set (0 <= Delta < 0.05 eV) and dependence of its permittivity drop on eps, gap,
    chemistry; offset a of y = a + p u by eps / gap tercile and family in P_all (generality check)
(g) availability of eps2 spectra in the JARVIS file on disk (checked; none)

Usage: .venv/bin/python -I scripts/posthoc_v1_2.py results/raw/run_<UTC>
Writes results/raw/posthoc_v1_2_<UTC>/*.csv and posthoc_summary.json.
"""
import datetime as dt
import json
import os
import sys
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats as sps  # noqa: E402

from pennresp.constants import N_BOOT  # noqa: E402
from pennresp.stats import ClusterIndex, ols_intercept, ols_origin, pct_ci, rng_for  # noqa: E402

RUN = os.path.abspath(sys.argv[1])
ts = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
OUT = os.path.join(ROOT, "results", "raw", f"posthoc_v1_2_{ts}")
os.makedirs(OUT)
t = pd.read_csv(os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
A = t[t["pop__P_all"].astype(bool)].reset_index(drop=True)
L = t[t["pop__P_L"].astype(bool)].reset_index(drop=True)
PL = t[t["pop__P_placebo"].astype(bool)].reset_index(drop=True)
bands = json.load(open(os.path.join(RUN, "02_controls_calibration", "calibrated_bands.json")))["bands"]
L2 = bands["L2"]
SUMMARY = {"label": "POST-HOC EXPLORATORY (v1.2); no pre-specified decision is changed", "run": os.path.relpath(RUN, ROOT)}
LAB = "POST-HOC EXPLORATORY"


# ------------------------------------------------------------------ fast cluster bootstrap on sufficient statistics
class Suff:
    """Per-cluster sums for OLS (origin and with intercept) of several (x, y) pairs; resampled by multinomial counts."""

    def __init__(self, d, name, B=N_BOOT):
        self.ci = ClusterIndex(d["formula"].values)
        self.cnt = self.ci.counts(rng_for(name), B)  # B x G
        self.d = d

    def sums(self, x, y, mask=None):
        w = np.ones(len(x)) if mask is None else mask.astype(float)
        bc = lambda v: np.bincount(self.ci.inv, weights=v * w, minlength=self.ci.G)  # noqa: E731
        x = np.asarray(x, float)
        y = np.asarray(y, float)
        s = {k: bc(v) for k, v in (("n", np.ones_like(x)), ("x", x), ("y", y), ("xx", x * x), ("xy", x * y))}
        return {k: v for k, v in s.items()}, {k: self.cnt @ v for k, v in s.items()}

    @staticmethod
    def fit(s, origin):
        if origin:
            return None, s["xy"] / s["xx"]
        n, sx, sy, sxx, sxy = s["n"], s["x"], s["y"], s["xx"], s["xy"]
        b = (n * sxy - sx * sy) / (n * sxx - sx ** 2)
        return (sy - b * sx) / n, b

    def est(self, x, y, mask=None, origin=False):
        s0, sb = self.sums(x, y, mask)
        s0 = {k: v.sum() for k, v in s0.items()}
        a0, b0 = self.fit(s0, origin)
        ab, bb = self.fit(sb, origin)
        return (a0, b0), (ab, bb)


def ci(v):
    lo, hi = pct_ci(v)
    return lo, hi


def row(**kw):
    kw.setdefault("label", LAB)
    return kw


# ------------------------------------------------------------------ (a) with-intercept first differences
ra = []
for nm, d in (("P_all", A), ("P_L", L)):
    S = Suff(d, f"posthoc_a_{nm}")
    dY, dX = -d["y"].values, d["dX"].values
    (_, bw0), (_, bw0b) = S.est(dX, dY, origin=True)
    (cw1, bw1), (cw1b, bw1b) = S.est(dX, dY)
    (aM, bM), (aMb, bMb) = S.est(d["X_M"].values, d["Y_M"].values)
    (aO, bO), (aOb, bOb) = S.est(d["X_O"].values, d["Y_O"].values)
    q = {"beta_W_origin": (bw0, bw0b), "beta_W_intercept": (bw1, bw1b), "c_W_intercept": (cw1, cw1b),
         "beta_B_MBJ": (bM, bMb), "beta_B_OPT": (bO, bOb),
         "delta_origin_MBJ": (bw0 - bM, bw0b - bMb), "delta_intercept_MBJ": (bw1 - bM, bw1b - bMb),
         "delta_origin_OPT": (bw0 - bO, bw0b - bOb), "delta_intercept_OPT": (bw1 - bO, bw1b - bOb)}
    for k, (pt, bs) in q.items():
        lo, hi = ci(bs)
        lo90, hi90 = pct_ci(bs, 0.90)
        ra.append(row(analysis="a_first_difference", population=nm, n=len(d), n_formulas=d["formula"].nunique(),
                      quantity=k, estimate=pt, ci_lo=lo, ci_hi=hi, ci90_lo=lo90, ci90_hi=hi90))
RA = pd.DataFrame(ra)
RA.to_csv(os.path.join(OUT, "a_with_intercept_first_difference.csv"), index=False)

# ------------------------------------------------------------------ (b) with-intercept quintile fits
rb = []
for nm, d in (("P_L", L), ("P_all", A)):
    d = d.copy()
    d["q"] = pd.qcut(d["EgO_over_EP"], 5, labels=False)
    S = Suff(d, f"posthoc_b_{nm}")
    slopes_b, slopes0_b = {}, {}
    for qq in range(5):
        m = (d["q"] == qq).values
        (a1, b1), (a1b, b1b) = S.est(d["u"].values, d["y"].values, mask=m)
        (_, b0), (_, b0b) = S.est(d["u"].values, d["y"].values, mask=m, origin=True)
        slopes_b[qq], slopes0_b[qq] = (b1, b1b), (b0, b0b)
        rb.append(row(analysis="b_quintile", population=nm, quintile=qq + 1, n=int(m.sum()),
                      EgO_over_EP_median=float(d.loc[m, "EgO_over_EP"].median()),
                      u_median=float(d.loc[m, "u"].median()),
                      p_origin=b0, p_origin_lo=ci(b0b)[0], p_origin_hi=ci(b0b)[1],
                      p_intercept=b1, p_intercept_lo=ci(b1b)[0], p_intercept_hi=ci(b1b)[1],
                      a_intercept=a1, a_lo=ci(a1b)[0], a_hi=ci(a1b)[1]))
    for kind, sb in (("intercept", slopes_b), ("origin", slopes0_b)):
        dd = sb[4][0] - sb[0][0]
        db = sb[4][1] - sb[0][1]
        rb.append(row(analysis="b_quintile_trend", population=nm, quintile="Q5-Q1", model=kind, n=len(d),
                      p_intercept=dd if kind == "intercept" else np.nan,
                      p_origin=dd if kind == "origin" else np.nan,
                      diff=dd, diff_lo=ci(db)[0], diff_hi=ci(db)[1]))
RB = pd.DataFrame(rb)
RB.to_csv(os.path.join(OUT, "b_with_intercept_quintiles.csv"), index=False)

# ------------------------------------------------------------------ (c) H1 on 3D-bulk only


def h1_variants(d, name):
    S = Suff(d, name)
    (_, p0), (_, p0b) = S.est(d["u"].values, d["y"].values, origin=True)
    (a1, p1), (a1b, p1b) = S.est(d["u"].values, d["y"].values)
    lo0, hi0 = ci(p0b)
    rel = "inside" if (lo0 >= L2[0] and hi0 <= L2[1]) else ("below" if hi0 < L2[0] else ("above" if lo0 > L2[1]
                                                                                           else "overlaps"))
    return dict(n=len(d), n_formulas=d["formula"].nunique(), p_origin=p0, p_origin_lo=lo0, p_origin_hi=hi0,
                L2_relation_origin=rel, p_intercept=p1, p_intercept_lo=ci(p1b)[0], p_intercept_hi=ci(p1b)[1],
                a_intercept=a1, a_lo=ci(a1b)[0], a_hi=ci(a1b)[1])


rc = []
for nm, d in (("P_L", L), ("P_all", A)):
    for dim in ("3D-bulk", "intercalated ion"):
        dd = d[d["dim_class"] == dim]
        rc.append(row(analysis="c_dimensionality", population=nm, subset=dim,
                      **h1_variants(dd, f"posthoc_c_{nm}_{dim}")))
    rc.append(row(analysis="c_dimensionality", population=nm, subset="all (reference)",
                  **h1_variants(d, f"posthoc_c_{nm}_all")))
RC = pd.DataFrame(rc)
RC.to_csv(os.path.join(OUT, "c_H1_3D_bulk.csv"), index=False)

# ------------------------------------------------------------------ (e) exclude y > 1 and MBJ gap > 12 eV
re_ = []
excl = lambda d: d[(d["y"] <= 1) & (d["Eg_M"] <= 12)]  # noqa: E731
for nm, d, keep in (("P_L", L, excl(L)), ("P_all", A, excl(A))):
    v = h1_variants(keep, f"posthoc_e_H1_{nm}")
    v["n_excluded_y_gt_1"] = int((d["y"] > 1).sum())
    v["n_excluded_EgM_gt_12"] = int((d["Eg_M"] > 12).sum())
    v["n_excluded_total"] = len(d) - len(keep)
    re_.append(row(analysis="e_H1_excluding_y_gt_1_EgM_gt_12", population=nm, **v))
Ae = excl(A).reset_index(drop=True)
S = Suff(Ae, "posthoc_e_H2")
(_, bw), (_, bwb) = S.est(Ae["dX"].values, -Ae["y"].values, origin=True)
(aB, bB), (aBb, bBb) = S.est(Ae["X_M"].values, Ae["Y_M"].values)
for k, pt, bs in (("beta_W", bw, bwb), ("beta_B", bB, bBb), ("delta", bw - bB, bwb - bBb)):
    lo90, hi90 = pct_ci(bs, 0.90)
    re_.append(row(analysis="e_H2_excluding_y_gt_1_EgM_gt_12", population="P_all", n=len(Ae),
                   n_formulas=Ae["formula"].nunique(), n_excluded_total=len(A) - len(Ae), quantity=k, estimate=pt,
                   ci_lo=ci(bs)[0], ci_hi=ci(bs)[1], ci90_lo=lo90, ci90_hi=hi90))
RE = pd.DataFrame(re_)
RE.to_csv(os.path.join(OUT, "e_exclusions_y_gt_1_EgM_gt_12.csv"), index=False)

# ------------------------------------------------------------------ (d) shared-input bias of rho(r, b): SYNTHETIC null
H = A[A["Delta"] >= 0.3].reset_index(drop=True)
aM_, bM_, _ = ols_intercept(A["X_M"].values, A["Y_M"].values)
aO_, bO_, _ = ols_intercept(A["X_O"].values, A["Y_O"].values)
r_obs = H["Y_M"].values - (aM_ + bM_ * H["X_M"].values)
rO_obs = H["Y_O"].values - (aO_ + bO_ * H["X_O"].values)
b_obs = -H["y"].values / H["dX"].values
dX = H["dX"].values
rho = lambda a, b: float(sps.spearmanr(a, b).statistic)  # noqa: E731
rho_obs, rhoO_obs = rho(r_obs, b_obs), rho(rO_obs, b_obs)
# bootstrap CI of the OPT-level variant (cluster, between fit re-estimated in each resample as in A-12)
ciA = ClusterIndex(A["formula"].values)
rngd = rng_for("posthoc_d_rhoO_boot")
bsO = []
for _ in range(N_BOOT):
    dd = A.iloc[ciA.draw(rngd)]
    a_, b_, _ = ols_intercept(dd["X_O"].values, dd["Y_O"].values)
    hh = dd[dd["Delta"] >= 0.3]
    bsO.append(rho(hh["Y_O"].values - (a_ + b_ * hh["X_O"].values), -hh["y"].values / hh["dX"].values))
# noise scale: robust SD of residuals of y about y = a + p u in the H3 set, split equally between the two levels.
# This attributes ALL residual scatter to independent noise, so it is an upper bound on the noise in each level.
_, _, res = ols_intercept(H["u"].values, H["y"].values)
sd_y = 1.4826 * np.median(np.abs(res - np.median(res)))
sig_cal = sd_y / np.sqrt(2)
SIGMAS = [0.0, 0.01, 0.02, 0.05, round(float(sig_cal), 4), 0.15]
NSIM = 500
rngs = rng_for("posthoc_d_simulation_SYNTHETIC")
n = len(H)
zr = sps.norm.ppf((sps.rankdata(r_obs) - 0.5) / n)
zrO = sps.norm.ppf((sps.rankdata(rO_obs) - 0.5) / n)
order_b = np.argsort(b_obs)
rd = []
for target in (0.0, -0.1, -0.2):
    rho_p = 2 * np.sin(np.pi * target / 6)  # Pearson of the Gaussian copula giving Spearman = target
    for sig in SIGMAS:
        sims_M, sims_O = [], []
        for _ in range(NSIM):
            for lvl, z, store in (("M", zr, sims_M), ("O", zrO, sims_O)):
                if target == 0.0:
                    j = rngs.permutation(n)  # true (b, dX) independent of the true r: no coupling
                else:
                    w = rho_p * z + np.sqrt(1 - rho_p ** 2) * rngs.standard_normal(n)
                    j = np.empty(n, int)
                    j[np.argsort(w)] = order_b  # entry with k-th smallest w receives the k-th smallest b
                eM = rngs.normal(0, sig, n)
                eO = rngs.normal(0, sig, n)
                r_true = r_obs if lvl == "M" else rO_obs
                b_star = b_obs[j] + (eM - eO) / dX[j]
                r_star = r_true + (eM if lvl == "M" else eO)
                store.append(rho(r_star, b_star))
        for lvl, sims in (("MBJ-level r (H3 as specified)", sims_M), ("OPT-level r (alternative)", sims_O)):
            sims = np.array(sims)
            rd.append(row(label="SYNTHETIC simulation (POST-HOC)", analysis="d_rho_shared_input_bias", r_level=lvl,
                          true_spearman=target, noise_sd_per_level=sig,
                          noise_sd_is_data_calibrated=bool(abs(sig - round(float(sig_cal), 4)) < 1e-12),
                          n=n, n_sim=NSIM, rho_mean=float(sims.mean()), rho_sd=float(sims.std(ddof=1)),
                          rho_q025=float(np.quantile(sims, 0.025)), rho_q975=float(np.quantile(sims, 0.975))))
RD = pd.DataFrame(rd)
# implied (bias-corrected) true Spearman: invert the simulated mapping true -> expected observed at each noise level
inv = []
for (lvl, sig), g in RD.groupby(["r_level", "noise_sd_per_level"]):
    g = g.sort_values("rho_mean")
    obs = rho_obs if lvl.startswith("MBJ") else rhoO_obs
    implied = float(np.interp(obs, g["rho_mean"], g["true_spearman"], left=np.nan, right=np.nan))
    if not np.isfinite(implied):  # linear extrapolation outside the simulated range
        k = np.polyfit(g["rho_mean"], g["true_spearman"], 1)
        implied = float(np.polyval(k, obs))
    inv.append(row(label="SYNTHETIC-based inversion (POST-HOC)", analysis="d_implied_true_rho", r_level=lvl,
                   noise_sd_per_level=sig, observed_rho=obs, implied_true_rho=implied,
                   noise_sd_is_data_calibrated=bool(abs(sig - round(float(sig_cal), 4)) < 1e-12)))
RD = pd.concat([RD, pd.DataFrame(inv)], ignore_index=True)
RD.to_csv(os.path.join(OUT, "d_rho_shared_input_bias_SYNTHETIC.csv"), index=False)
SUMMARY["d"] = {"rho_r_b_observed_MBJ_level": rho_obs, "rho_rO_b_observed_OPT_level": rhoO_obs,
                "rho_rO_b_ci95": list(ci(bsO)), "noise_sd_y_robust": float(sd_y),
                "noise_sd_per_level_calibrated_upper_bound": float(sig_cal), "n": n}

# ------------------------------------------------------------------ (f) placebo characterisation
P = PL.copy()
P["rel_drop_eps_minus_1"] = 1 - (P["eps_M"] - 1) / (P["eps_O"] - 1)
P["rel_drop_eps"] = 1 - P["eps_M"] / P["eps_O"]
P["rel_drop_n"] = 1 - np.sqrt(P["eps_M"] / P["eps_O"])
P["ln_eps_O"] = np.log(P["eps_O"])
P["chem"] = np.where(P["has_tm"], "contains group 3-10 metal",
                     np.where(P["has_filled_d"], "filled-d (no group 3-10)", "light/other sp"))
cols = ["jid", "formula", "family", "chem", "dim_class", "crystal_system", "spg", "icsd", "Eg_O", "Eg_M", "Delta",
        "eps_O", "eps_M", "y", "rel_drop_eps_minus_1", "rel_drop_eps", "rel_drop_n", "hbar_wp_A", "E_P",
        "EgO_over_EP", "magmom"]
P[cols].sort_values("y").to_csv(os.path.join(OUT, "f_placebo_entries.csv"), index=False)


def describe(d, name):
    q = lambda c, p: float(d[c].quantile(p))  # noqa: E731
    out = {"set": name, "n": len(d), "n_formulas": d["formula"].nunique()}
    for c in ("Eg_O", "Eg_M", "Delta", "eps_O", "eps_M", "y"):
        out[f"{c}_median"], out[f"{c}_q25"], out[f"{c}_q75"] = q(c, .5), q(c, .25), q(c, .75)
        out[f"{c}_min"], out[f"{c}_max"] = float(d[c].min()), float(d[c].max())
    out["share_3D_bulk"] = float((d["dim_class"] == "3D-bulk").mean())
    out["share_has_tm"] = float(d["has_tm"].mean())
    out["share_filled_d"] = float((d["has_filled_d"] & ~d["has_tm"]).mean())
    out["share_light"] = float(d["is_light"].mean())
    out["share_icsd"] = float(d["icsd"].mean())
    for f, c in d["family"].value_counts().items():
        out[f"family_{f}"] = int(c)
    return out


SUMMARY["f_n_Delta_exactly_0"] = int((P["Delta"] == 0).sum())
SUMMARY["f_n_y_negative"] = int((P["y"] < 0).sum())
desc = pd.DataFrame([describe(P, "P_placebo"), describe(A, "P_all"),
                     describe(A[A["eps_O"] >= P["eps_O"].quantile(0.25)], "P_all with eps_O >= placebo Q1")])
desc.insert(0, "label", LAB)
desc.to_csv(os.path.join(OUT, "f_placebo_vs_P_all_description.csv"), index=False)

# dependence of the placebo drop on eps, gap and chemistry
ciP = ClusterIndex(P["formula"].values)
rngf = rng_for("posthoc_f_placebo")
draws = [ciP.draw(rngf) for _ in range(N_BOOT)]
rf = []
for cov in ("ln_eps_O", "Eg_O", "Eg_M", "Delta", "hbar_wp_A", "EgO_over_EP"):
    pt = rho(P[cov].values, P["y"].values)
    bs = [rho(P[cov].values[i], P["y"].values[i]) for i in draws]
    rf.append(row(analysis="f_placebo_spearman_y_vs", covariate=cov, n=len(P), estimate=pt, ci_lo=ci(bs)[0],
                  ci_hi=ci(bs)[1], p_value_uncorrected=float(sps.spearmanr(P[cov], P["y"]).pvalue)))
X = np.column_stack([np.ones(len(P)), P["ln_eps_O"].values, P["Eg_O"].values])


def mreg(idx):
    coef, *_ = np.linalg.lstsq(X[idx], P["y"].values[idx], rcond=None)
    return coef


c0 = mreg(np.arange(len(P)))
cb = np.array([mreg(i) for i in draws])
for k, nmk in enumerate(("intercept", "ln_eps_O", "Eg_O")):
    rf.append(row(analysis="f_placebo_OLS_y_on_lneps_EgO", covariate=nmk, n=len(P), estimate=float(c0[k]),
                  ci_lo=ci(cb[:, k])[0], ci_hi=ci(cb[:, k])[1]))
for grp_col in ("family", "chem", "dim_class"):
    g = P.groupby(grp_col)["y"]
    groups = [v.values for _, v in g if len(v) >= 5]
    kw = sps.kruskal(*groups) if len(groups) >= 2 else None
    for lev, v in g:
        idxs = np.flatnonzero(P[grp_col].values == lev)
        bs = []
        for i in draws:
            ii = i[np.isin(i, idxs)]
            if len(ii):
                bs.append(np.median(P["y"].values[ii]))
        rf.append(row(analysis=f"f_placebo_median_y_by_{grp_col}", covariate=str(lev), n=len(v),
                      estimate=float(np.median(v)), ci_lo=ci(bs)[0] if len(bs) > 10 else np.nan,
                      ci_hi=ci(bs)[1] if len(bs) > 10 else np.nan,
                      kruskal_H_groups_n_ge_5=float(kw.statistic) if kw else np.nan,
                      kruskal_p_groups_n_ge_5=float(kw.pvalue) if kw else np.nan))
for c in ("y", "rel_drop_eps_minus_1", "rel_drop_eps", "rel_drop_n"):
    bs = [np.median(P[c].values[i]) for i in draws]
    rf.append(row(analysis="f_placebo_median_drop", covariate=c, n=len(P), estimate=float(P[c].median()),
                  ci_lo=ci(bs)[0], ci_hi=ci(bs)[1], share_positive=float((P[c] > 0).mean())))
RF = pd.DataFrame(rf)
RF.to_csv(os.path.join(OUT, "f_placebo_dependence.csv"), index=False)

# generality: offset a of y = a + p u in P_all by eps_O tercile, E_g,O tercile and family (joint cluster bootstrap)
d = A.copy()
d["eps_tercile"] = pd.qcut(d["eps_O"], 3, labels=["low", "mid", "high"]).astype(str)
d["gap_tercile"] = pd.qcut(d["Eg_O"], 3, labels=["low", "mid", "high"]).astype(str)
S = Suff(d, "posthoc_f_offset_P_all")
rg = []
for gcol in ("eps_tercile", "gap_tercile", "family"):
    for lev in sorted(d[gcol].unique()):
        m = (d[gcol] == lev).values
        (a1, b1), (a1b, b1b) = S.est(d["u"].values, d["y"].values, mask=m)
        rg.append(row(analysis="f_offset_by_group_P_all", group_type=gcol, group=lev, n=int(m.sum()),
                      eps_O_median=float(d.loc[m, "eps_O"].median()), Eg_O_median=float(d.loc[m, "Eg_O"].median()),
                      a_intercept=a1, a_lo=ci(a1b)[0], a_hi=ci(a1b)[1], p_intercept=b1, p_lo=ci(b1b)[0],
                      p_hi=ci(b1b)[1]))
# near-zero exposure entries in P_all (u < 0.02): median y (broader analogue of the placebo)
nz = A[A["u"] < 0.02]
bsn = []
cin = ClusterIndex(nz["formula"].values)
rgn = rng_for("posthoc_f_near_zero_u")
for _ in range(N_BOOT):
    bsn.append(np.median(nz["y"].values[cin.draw(rgn)]))
rg.append(row(analysis="f_near_zero_u_P_all", group_type="u < 0.02", group="P_all", n=len(nz),
              eps_O_median=float(nz["eps_O"].median()), Eg_O_median=float(nz["Eg_O"].median()),
              a_intercept=float(np.median(nz["y"])), a_lo=ci(bsn)[0], a_hi=ci(bsn)[1]))
RG = pd.DataFrame(rg)
RG.to_csv(os.path.join(OUT, "f_offset_generality_P_all.csv"), index=False)

# ------------------------------------------------------------------ (g) eps2 spectra on disk?
zp = os.path.join(ROOT, "data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip")
with zipfile.ZipFile(zp) as z:
    recs = json.loads(z.read(z.namelist()[0]))
keys = set()
for r in recs:
    keys |= set(r)
spec_like = sorted(k for k in keys if any(s in k.lower() for s in ("eps", "spectr", "optic", "dielec", "imag")))
n_numeric_lists = {k: sum(1 for r in recs if isinstance(r.get(k), list) and len(r[k]) > 20 and
                          all(isinstance(x, (int, float)) for x in r[k][:20])) for k in keys}
raw_kinds = {}
for r in recs:
    for x in r.get("raw_files", []) or []:
        k = str(x).split(",")[0]
        raw_kinds[k] = raw_kinds.get(k, 0) + 1
SUMMARY["g"] = {"eps2_spectra_in_file": False, "fields_matching_eps_optic_dielec": spec_like,
                "fields_with_numeric_lists_len_gt_20": {k: v for k, v in n_numeric_lists.items() if v},
                "raw_files_archive_kinds_counts": raw_kinds,
                "note": "only static IPA tensors (epsx..z, mepsx..z) and DFPT scalars are in the file; eps2(omega) "
                        "would need per-entry OPT-LOPTICS / TBMBJ archives (separate figshare downloads), not done"}
del recs

# ------------------------------------------------------------------ summary + figure source data
SUMMARY["a"] = RA.to_dict("records")
SUMMARY["c"] = RC.to_dict("records")
SUMMARY["e"] = RE.to_dict("records")
json.dump(SUMMARY, open(os.path.join(OUT, "posthoc_summary.json"), "w"), indent=1, default=float)
fig = []
for _, r in P.iterrows():
    fig.append({"panel": "a_placebo_points", "x": r["eps_O"], "y": r["y"], "group": r["chem"], "x2": r["Eg_O"]})
for _, r in RB[RB["analysis"] == "b_quintile"].iterrows():
    fig.append({"panel": "b_quintiles", "population": r["population"], "x": r["EgO_over_EP_median"],
                "y": r["p_origin"], "lo": r["p_origin_lo"], "hi": r["p_origin_hi"], "group": "through origin"})
    fig.append({"panel": "b_quintiles", "population": r["population"], "x": r["EgO_over_EP_median"],
                "y": r["p_intercept"], "lo": r["p_intercept_lo"], "hi": r["p_intercept_hi"], "group": "with intercept"})
for _, r in RD[RD["analysis"] == "d_rho_shared_input_bias"].iterrows():
    fig.append({"panel": "c_rho_null_SYNTHETIC", "group": r["r_level"], "x": r["noise_sd_per_level"],
                "y": r["rho_mean"], "lo": r["rho_q025"], "hi": r["rho_q975"], "true_spearman": r["true_spearman"],
                "calibrated": r["noise_sd_is_data_calibrated"]})
fig.append({"panel": "c_rho_observed", "group": "MBJ-level r (H3 as specified)", "y": rho_obs})
fig.append({"panel": "c_rho_observed", "group": "OPT-level r (alternative)", "y": rhoO_obs,
            "lo": ci(bsO)[0], "hi": ci(bsO)[1]})
pd.DataFrame(fig).to_csv(os.path.join(OUT, "figS5_posthoc.csv"), index=False)
print("output:", OUT)
print(RA.to_string())
print(RB.to_string())
print(RC.to_string())
print(RE.to_string())
print(RD.to_string())
print(json.dumps(SUMMARY["d"], indent=1))
print(RF.to_string())
print(RG.to_string())
print(desc.T.to_string())
