"""A-38 figures, drawn only from CSV/JSON files in results/revision/experiment/. Post-review new analyses.

Run: .venv/bin/python -I scripts/expt2/figures.py
"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "results/revision/experiment"
A = EXP / "analysis"
FIG = EXP / "figures"
FIG.mkdir(exist_ok=True)
TIER_C = {"Q1": "#1f5f99", "Q2": "#d9822b"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

S = pd.read_csv(A / "set_S_primary.csv")
R = pd.read_csv(A / "results_by_set.csv")
Dl = pd.read_csv(A / "light_vs_nonlight.csv")
summ = json.load(open(A / "summary.json"))
bands = summ["bands"]


def val(set_, stat):
    r = R[(R["set"] == set_) & (R["stat"] == stat)].iloc[0]
    return r["value"], r["ci_lo"], r["ci_hi"]


# ---- Fig A1: y vs u (experiment and MBJ) on S_primary
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
umax = S["u"].max() * 1.05
uu = np.linspace(0, umax, 50)
for k, (col, lab, stat) in enumerate((("y_exp", "OPT → experiment", "p_exp_V2"),
                                      ("y", "OPT → TB-mBJ (same crystals)", "p_eff_MBJ_same"))):
    for t, g in S.groupby("tier"):
        ax[k].scatter(g["u"], g[col], s=14, color=TIER_C.get(t, "grey"), alpha=0.8, label=f"{t} (n={len(g)})",
                      edgecolor="none")
    p, lo, hi = val("S_primary", stat)
    ax[k].plot(uu, p * uu, color="k", lw=1.2, label=f"slope {p:.2f} [{lo:.2f}, {hi:.2f}]")
    ax[k].fill_between(uu, lo * uu, hi * uu, color="k", alpha=0.12, lw=0)
    ax[k].set_xlabel("u = ln(1 + Δ/E_P)")
    ax[k].set_title(lab, fontsize=9)
    ax[k].axhline(0, color="grey", lw=0.5)
    ax[k].legend(frameon=False, fontsize=7, loc="upper left")
ax[0].set_ylabel("y = ln[(ε_O − 1)/(ε − 1)]")
fig.suptitle("A-38 (post-review): exponent on the expanded experimental set S_primary", fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "figA1_exponent_scatter.png", dpi=200)
fig.savefig(FIG / "figA1_exponent_scatter.pdf")
plt.close(fig)

# ---- Fig A2: forest plot of p_exp, p_eff across sets
sets = ["S_primary", "S_asfrozen", "S_Q1", "S_all", "S_uncorr", "S_r25", "S_r75", "S_noR2", "S_new", "S_H5overlap"]
fig, ax = plt.subplots(figsize=(6.0, 4.2))
for i, s in enumerate(sets):
    for stat, c, dy in (("p_exp_V2", "#1f5f99", -0.15), ("p_eff_MBJ_same", "#b03a2e", 0.15)):
        p, lo, hi = val(s, stat)
        ax.errorbar(p, i + dy, xerr=[[p - lo], [hi - p]], fmt="o", color=c, ms=4, capsize=2,
                    label={"p_exp_V2": "p_exp (OPT→expt)", "p_eff_MBJ_same": "p_eff (OPT→MBJ)"}[stat] if i == 0 else None)
    n = int(R[(R["set"] == s)].iloc[0]["n"])
    ax.text(3.45, i, f"n={n}", va="center", fontsize=7)
for b, c in (("L1", "#9ecae1"), ("L2", "#fcbba1")):
    ax.axvspan(*bands[b], color=c, alpha=0.4, lw=0)
    ax.text(np.mean(bands[b]), len(sets) - 0.3, b, ha="center", fontsize=8)
ax.axvline(1.706, color="grey", ls=":", lw=1)
ax.text(1.706, -0.9, "frozen H5\n(49) 1.706", ha="center", fontsize=6, color="grey")
ax.set_yticks(range(len(sets)))
ax.set_yticklabels(sets)
ax.invert_yaxis()
ax.set_xlim(0.6, 3.7)
ax.set_xlabel("through-origin slope (95% cluster-bootstrap CI)")
ax.legend(frameon=False, fontsize=7, loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "figA2_exponent_forest.png", dpi=200)
fig.savefig(FIG / "figA2_exponent_forest.pdf")
plt.close(fig)

# ---- Fig B: Moss cross-section
fig, ax = plt.subplots(1, 3, figsize=(8.4, 3.0), sharey=True)
b1 = S[np.isfinite(S["Eg_V1"])]
for k, (x, y, lab, stat, d) in enumerate((("Eg_V1", "eps_exp", "experiment (Matbench gap)", "beta_exp_b1", b1),
                                          ("Eg_O", "eps_O", "OptB88vdW", "beta_OPT_b1", b1),
                                          ("Eg_M", "eps_M", "TB-mBJ", "beta_MBJ_b1", b1))):
    X, Y = np.log(d[x]), np.log(d[y] - 1)
    ax[k].scatter(X, Y, s=12, color="#555555", alpha=0.7, edgecolor="none")
    b, lo, hi = val("S_primary", stat)
    a = np.mean(Y) - b * np.mean(X)
    xx = np.linspace(X.min(), X.max(), 20)
    ax[k].plot(xx, a + b * xx, color="#b03a2e", lw=1.2)
    ax[k].set_title(f"{lab}\nβ = {b:.2f} [{lo:.2f}, {hi:.2f}], n={len(d)}", fontsize=8)
    ax[k].set_xlabel("ln E_g (eV)")
ax[0].set_ylabel("ln(ε − 1)")
fig.tight_layout()
fig.savefig(FIG / "figB_moss_cross_section.png", dpi=200)
fig.savefig(FIG / "figB_moss_cross_section.pdf")
plt.close(fig)

# ---- Fig C: MdARE by predictor, S_primary and sensitivity sets
names = ["B1_raw_OPT", "B2_raw_MBJ", "B3_OPT_penn_pL", "B4_OPT_penn_p2", "B5_OPT_penn_p1", "B6_Moss_95eV"]
short = ["B1 raw OPT", "B2 raw MBJ", "B3 Penn p̂_L", "B4 Penn p=2", "B5 Penn p=1", "B6 Moss"]
fig, ax = plt.subplots(figsize=(6.4, 3.2))
for j, s in enumerate(["S_primary", "S_asfrozen", "S_Q1", "S_all"]):
    for i, nm in enumerate(names):
        v, lo, hi = val(s, "MdARE_" + nm)
        ax.errorbar(i + (j - 1.5) * 0.17, v, yerr=[[v - lo], [hi - v]], fmt="os^D"[j], ms=3.5, capsize=1.5,
                    color=["#1f5f99", "#7f7f7f", "#2ca02c", "#d9822b"][j], label=s if i == 0 else None)
ax.set_xticks(range(len(names)))
ax.set_xticklabels(short, rotation=20)
ax.set_ylabel("MdARE of n (%)")
ax.legend(frameon=False, fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "figC_mdare_predictors.png", dpi=200)
fig.savefig(FIG / "figC_mdare_predictors.pdf")
plt.close(fig)

# ---- Fig D: light vs non-light (S_primary)
d = Dl[Dl["set"] == "S_primary"].set_index("stat")
stats = ["p_exp_V2", "p_eff_MBJ_same", "D_a"]
fig, ax = plt.subplots(figsize=(5.0, 2.8))
for i, st in enumerate(stats):
    for which, c, dy in (("light", "#2ca02c", -0.12), ("nonlight", "#7f7f7f", 0.12)):
        v = d.loc[st, which]
        lo, hi = d.loc[st, which + "_ci_lo"], d.loc[st, which + "_ci_hi"]
        ax.errorbar(v, i + dy, xerr=[[v - lo], [hi - v]], fmt="o", color=c, ms=4, capsize=2,
                    label=f"{which} (n={int(d.loc[st, 'n_' + which])})" if i == 0 else None)
ax.set_yticks(range(len(stats)))
ax.set_yticklabels(["p_exp", "p_eff (MBJ)", "D_a = p_eff − p_exp"])
ax.axvline(0, color="grey", lw=0.5)
ax.invert_yaxis()
ax.legend(frameon=False, fontsize=7)
ax.set_xlabel("estimate (95% CI)")
fig.tight_layout()
fig.savefig(FIG / "figD_light_vs_nonlight.png", dpi=200)
fig.savefig(FIG / "figD_light_vs_nonlight.pdf")
plt.close(fig)

# ---- Fig S1: n_D -> eps_inf calibration (leave-one-formula-out)
L = pd.read_csv(EXP / "build/calibration_loo.csv")
fig, ax = plt.subplots(figsize=(3.4, 3.2))
ax.scatter(L["eps_wdd"], L["eps_D"], s=14, color="#bbbbbb", label="uncorrected n_D²")
ax.scatter(L["eps_wdd"], L["eps_pred"], s=14, color="#1f5f99", label="corrected (LOFO r)")
m = [min(L["eps_wdd"].min(), L["eps_pred"].min()) * 0.95, max(L["eps_D"].max(), L["eps_wdd"].max()) * 1.05]
ax.plot(m, m, color="k", lw=0.7)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("ε∞ from WDD dispersion fit")
ax.set_ylabel("ε from single wavelength (589.3 nm)")
ax.legend(frameon=False, fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "figS1_nD_calibration.png", dpi=200)
fig.savefig(FIG / "figS1_nD_calibration.pdf")
plt.close(fig)
print("figures written to", FIG)
