"""Supplementary Fig. 2: H1 residual diagnostics. Reads only figS2_h1_diagnostics.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "figS2_h1_diagnostics.csv"))
fig, axs = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM), gridspec_kw={"wspace": 0.3})
for ax, col, xl, letter in ((axs[0], "u", "$u = \\ln(1+\\Delta/E_{\\mathrm{P}})$", "a"),
                            (axs[1], "EgO_over_EP", "$E_{\\mathrm{g,O}}/E_{\\mathrm{P}}$", "b")):
    ax.scatter(d[col], d.resid, s=3, color=C["black"], alpha=0.4, lw=0, rasterized=True)
    q = pd.qcut(d[col], 10)
    m = d.groupby(q, observed=True).agg(x=(col, "median"), r=("resid", "median"))
    ax.plot(m.x, m.r, "o-", color=C["verm"], ms=3, lw=1, label="decile medians")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylim(-0.6, 0.8)
    ax.set_xlabel(xl)
    ax.set_ylabel("Residual of through-origin fit")
    ax.legend(loc="upper right", fontsize=7)
    xmax = 0.45 if col == "u" else np.inf
    n_out = int(((d.resid < -0.6) | (d.resid > 0.8) | (d[col] > xmax)).sum())
    ax.text(0.98, 0.03, f"n = {len(d)} ({n_out} outside axes)", transform=ax.transAxes, ha="right", fontsize=7)
    panel(ax, letter, x=-0.15)
axs[0].set_xlim(0, 0.45)
save(fig, "figS2_h1_diagnostics")
