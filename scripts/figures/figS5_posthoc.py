"""Supplementary Fig. 5 (POST-HOC, v1.2): placebo permittivity drop vs eps_O; with-intercept quintile exponents;
shared-input bias of rho(r, b) from a SYNTHETIC null simulation. Reads only figS5_posthoc.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "figS5_posthoc.csv"))
fig, axs = plt.subplots(1, 3, figsize=(DOUBLE, 62 * MM), gridspec_kw={"wspace": 0.45})

# a: placebo entries
ax = axs[0]
a = d[d.panel == "a_placebo_points"]
cols = {"contains group 3-10 metal": C["blue"], "filled-d (no group 3-10)": C["orange"], "light/other sp": C["green"]}
for g, col in cols.items():
    s = a[a.group == g]
    ax.scatter(s.x, s.y, s=9, color=col, lw=0, alpha=0.85, label=f"{g} (n = {len(s)})")
ax.axhline(0, color=C["grey"], lw=0.6)
ax.axhline(a.y.median(), color=C["black"], lw=0.8, ls="--")
ax.axhspan(-0.02, 0.02, color=C["grey"], alpha=0.2, lw=0)
ax.set_xscale("log")
ax.set_xticks([3, 10, 30])
ax.set_xticklabels(["3", "10", "30"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_ylim(-0.45, 0.68)
ax.set_xlabel("$\\bar\\varepsilon_O$ (placebo set, $\\Delta$ < 0.05 eV)")
ax.set_ylabel("$y = \\ln[(\\bar\\varepsilon_O-1)/(\\bar\\varepsilon_M-1)]$")
ax.legend(loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1)
panel(ax, "a", x=-0.3)

# b: quintile exponents, through origin vs with intercept (P_L and P_all)
ax = axs[1]
b = d[d.panel == "b_quintiles"]
sty = {("P_L", "through origin"): (C["orange"], "o", -0.004), ("P_L", "with intercept"): (C["orange"], "s", 0.004),
       ("P_all", "through origin"): (C["grey"], "o", -0.004), ("P_all", "with intercept"): (C["grey"], "s", 0.004)}
for (pop, mod), (col, mk, dx) in sty.items():
    s = b[(b.population == pop) & (b.group == mod)].sort_values("x")
    ax.errorbar(s.x + dx, s.y, yerr=[s.y - s.lo, s.hi - s.y], fmt=mk, ms=3, color=col, capsize=1.5, lw=0.8,
                mfc=col if mod == "through origin" else "white",
                label=("$P_L$" if pop == "P_L" else "$P_{all}$") + f", {mod}")
ax.set_xlabel("median $E_{g,O}/E_P$ of quintile")
ax.set_ylabel("$\\hat p$ (95% CI)")
ax.set_ylim(0.9, 3.9)
ax.set_yticks([1.0, 1.5, 2.0, 2.5, 3.0])
ax.legend(fontsize=6, loc="upper right", ncol=2, columnspacing=0.6, handletextpad=0.2)
panel(ax, "b", x=-0.3)

# c: shared-input bias (SYNTHETIC)
ax = axs[2]
c = d[d.panel == "c_rho_null_SYNTHETIC"]
obs = d[d.panel == "c_rho_observed"]
for lvl, col in (("MBJ-level r (H3 as specified)", C["verm"]), ("OPT-level r (alternative)", C["blue"])):
    for ts, ls in ((0.0, "-"), (-0.2, ":")):
        s = c[(c.group == lvl) & (c.true_spearman == ts)].sort_values("x")
        s = s[s.x <= 0.1]
        ax.plot(s.x, s.y, ls=ls, color=col, lw=1)
        ax.fill_between(s.x, s.lo, s.hi, color=col, alpha=0.12, lw=0)
    o = obs[obs.group == lvl].y.iloc[0]
    ax.axhline(o, color=col, lw=0.8, ls="--")
cal = c[c.calibrated.astype(str) == "True"].x.iloc[0]
ax.axvline(cal, color=C["grey"], lw=0.6)
ax.text(cal - 0.001, -0.29, "noise upper\nbound", fontsize=6, color=C["grey"], va="bottom", ha="right")
ax.set_xlabel("noise SD per level in ln($\\bar\\varepsilon$ - 1)")
ax.set_ylabel("Spearman $\\rho(r, b)$ (simulated)")
ax.plot([], [], color=C["verm"], label="$r$ at TB-mBJ level (H3)")
ax.plot([], [], color=C["blue"], label="$r$ at OptB88vdW level")
ax.plot([], [], color="k", ls="-", label="true $\\rho$ = 0")
ax.plot([], [], color="k", ls=":", label="true $\\rho$ = -0.2")
ax.plot([], [], color="k", ls="--", label="observed")
ax.legend(fontsize=6, loc="upper left", ncol=2, columnspacing=0.6, handletextpad=0.3)
ax.set_ylim(-0.3, 0.36)
panel(ax, "c", x=-0.3)
save(fig, "figS5_posthoc")
