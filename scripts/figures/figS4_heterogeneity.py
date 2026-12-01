"""Supplementary Fig. 4: p_eff by anion family and crystal system (S12, descriptive). Reads only figS4_heterogeneity.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "figS4_heterogeneity.csv"))
fig, axs = plt.subplots(1, 2, figsize=(DOUBLE, 60 * MM), gridspec_kw={"wspace": 0.55})
for ax, gt, letter in ((axs[0], "family", "a"), (axs[1], "crystal_system", "b")):
    g = d[d.group_type == gt].sort_values("p_hat")
    y = np.arange(len(g))
    ax.axvspan(g.L2_lo.iloc[0], g.L2_hi.iloc[0], color=C["green"], alpha=0.2, lw=0)
    ax.errorbar(g.p_hat, y, xerr=[g.p_hat - g.ci_lo, g.ci_hi - g.p_hat], fmt="o", color=C["black"], ms=3, capsize=2, lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{str(a).replace('_', ' ')} (n = {int(n)})" for a, n in zip(g.group, g.n)])
    ax.set_xlabel("$\\hat p_{\\mathrm{eff}}$ in $P_{\\mathrm{all}}$ (95% CI)")
    ax.set_xlim(1.6, 3.8)
    panel(ax, letter, x=-0.5)
save(fig, "figS4_heterogeneity")
