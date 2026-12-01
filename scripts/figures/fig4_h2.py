"""Fig. 4: within/between decomposition (H2). Reads only fig4_h2.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig4_h2.csv"))
fig, axs = plt.subplots(1, 2, figsize=(DOUBLE, 68 * MM), gridspec_kw={"width_ratios": [1.35, 1], "wspace": 0.35})
ax = axs[0]
pts = d[(d.panel == "a") & (d.series == "P_all MBJ level")]
ax.hexbin(pts.X_M, pts.Y_M, gridsize=45, cmap="Greys", mincnt=1, bins="log", linewidths=0.1)
ar = d[(d.panel == "a") & (d.series.str.startswith("arrow"))]
for _, r in ar.iterrows():
    ax.annotate("", xy=(r.X_M, r.Y_M), xytext=(r.X_O, r.Y_O),
                arrowprops=dict(arrowstyle="-|>", color=C["verm"], lw=0.3, alpha=0.35, mutation_scale=3))
b = d[d.panel == "b"].set_index("series")
aB = float(d[(d.panel == "params") & (d.series == "alpha_B")].est.iloc[0])
xx = np.linspace(pts.X_M.min(), pts.X_M.max(), 20)
ax.plot(xx, aB + b.loc["beta_B", "est"] * xx, color=C["blue"], lw=1.3,
        label=f"between (MBJ level): slope {b.loc['beta_B', 'est']:.2f}")
x0 = 1.0
ax.plot(xx, aB + b.loc["beta_B", "est"] * x0 + b.loc["beta_W", "est"] * (xx - x0), color=C["verm"], lw=1.3, ls="--",
        label=f"within (OPT→MBJ): slope {b.loc['beta_W', 'est']:.2f}")
ax.set_xlabel("$\\ln E_{\\mathrm{g}}$ (eV)")
ax.set_ylabel("$\\ln(\\bar\\varepsilon - 1)$")
ax.legend(loc="lower left", fontsize=7)
ax.text(0.98, 0.97, "grey: $P_{\\mathrm{all}}$ at MBJ level (n = 4,468)\narrows: 300 random OPT→MBJ pairs",
        transform=ax.transAxes, ha="right", va="top", fontsize=7)
panel(ax, "a", x=-0.13)
ax = axs[1]
order = [("beta_W", "$\\beta_{\\mathrm{W}}$ within"), ("beta_B", "$\\beta_{\\mathrm{B}}$ between"),
         ("delta", "$\\delta = \\beta_{\\mathrm{W}} - \\beta_{\\mathrm{B}}$"),
         ("penn_2b_lnwp", "$2\\,b(\\ln\\hbar\\omega_{\\mathrm{p}})$"), ("penn_minus2b_lnEP", "$-2\\,b(\\ln E_{\\mathrm{P,M}})$")]
cols = [C["verm"], C["blue"], C["black"], C["green"], C["purple"]]
y = np.arange(len(order))[::-1]
for yi, (k, lab), col in zip(y, order, cols):
    r = b.loc[k]
    ax.barh(yi, r.est, color=col, alpha=0.8, height=0.55)
    ax.errorbar(r.est, yi, xerr=[[r.est - r.lo], [r.hi - r.est]], color="k", capsize=2, lw=0.8)
    ax.text(r.hi + 0.05 if r.est >= 0 else r.lo - 0.05, yi, f"{r.est:.3f}".replace("-", "\u2212"), va="center",
            ha="left" if r.est >= 0 else "right", fontsize=7)
ax.axvline(0, color="k", lw=0.6)
ax.axvspan(-0.15, 0.15, color=C["grey"], alpha=0.12, lw=0)
ax.set_yticks(y)
ax.set_yticklabels([o[1] for o in order])
ax.set_xlim(-1.85, 0.8)
ax.set_xlabel("Slope on $\\ln E_{\\mathrm{g}}$ (95% cluster-bootstrap CI)")
ax.axhline(1.5, color=C["grey"], lw=0.4)
ax.text(-1.8, 0.95, "Penn decomposition\nof $\\beta_{\\mathrm{B}}$", fontsize=7, va="center", color=C["grey"])
panel(ax, "b", x=-0.42)
save(fig, "fig4_h2")
