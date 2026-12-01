"""Fig. 5: super-Mossian test (H3). Reads only fig5_h3.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, MM, SINGLE, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig5_h3.csv"))
fig, axs = plt.subplots(1, 2, figsize=(SINGLE * 1.55, 60 * MM), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.5})
ax = axs[0]
a = d[d.panel == "a"]
inside = a[(a.b > -3) & (a.b < 0.5)]
hb = ax.hexbin(inside.b, inside.r, gridsize=40, cmap="Blues", mincnt=1, bins="log", linewidths=0.1)
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("Within-material elasticity $b$")
ax.set_ylabel("Super-Mossian residual $r$")
ax.text(0.03, 0.97, f"n = {len(a):,} ($\\Delta \\geq$ 0.3 eV)\n{len(a) - len(inside)} outside $-3<b<0.5$",
        transform=ax.transAxes, va="top", fontsize=7)
panel(ax, "a", x=-0.3)
ax = axs[1]
b = d[d.panel == "b"].set_index("series")
lab = {"rho_r_b": "$\\rho(r, b)$\n(H3)", "rho_r_lnwp": "$\\rho(r, \\ln\\hbar\\omega_{\\mathrm{p}})$\n(density route)"}
for i, k in enumerate(["rho_r_b", "rho_r_lnwp"]):
    r = b.loc[k]
    ax.errorbar(i, r.est, yerr=[[r.est - r.lo], [r.hi - r.est]], fmt="o", color=[C["blue"], C["green"]][i], ms=4,
                capsize=2.5, lw=1)
ax.axhspan(-1, -0.2, color=C["verm"], alpha=0.12, lw=0)
ax.text(0.5, -0.27, "H3 support region\n($\\rho \\leq -0.2$)", ha="center", fontsize=7, color=C["verm"], va="top")
ax.axhline(0, color="k", lw=0.5)
ax.axhline(-0.1, color=C["grey"], lw=0.6, ls=":")
ax.set_xticks([0, 1])
ax.set_xticklabels([lab["rho_r_b"], lab["rho_r_lnwp"]])
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.45, 0.2)
ax.set_ylabel("Spearman $\\rho$ (95% CI)")
panel(ax, "b", x=-0.55)
save(fig, "fig5_h3")
