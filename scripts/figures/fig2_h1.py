"""Fig. 2: primary test H1. Reads only results/figure_source_data/fig2_h1.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import BAND, C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig2_h1.csv"), low_memory=False)
P = d[d.panel == "params"].set_index("series")["p_hat"].astype(float).to_dict()
fig, axs = plt.subplots(1, 3, figsize=(DOUBLE, 62 * MM), gridspec_kw={"width_ratios": [1.25, 1, 0.9], "wspace": 0.42})
ax = axs[0]
pts = d[d.panel == "a"]
umax = 0.42
uu = np.linspace(0, umax, 50)
for k in ("L1", "L2", "L3"):
    ax.fill_between(uu, P[f"{k}_lo"] * uu, P[f"{k}_hi"] * uu, color=BAND[k], alpha=0.22, lw=0)
    ul = 0.405 if k != "L3" else 0.36
    ax.text(ul, (P[f"{k}_lo"] + P[f"{k}_hi"]) / 2 * ul + (0.06 if k == "L3" else 0), k, color=BAND[k], va="center",
            ha="center", fontsize=7, fontweight="bold")
ax.scatter(pts.u.astype(float), pts.y.astype(float), s=3, color=C["black"], alpha=0.45, lw=0, rasterized=True)
ax.plot(uu, P["p_hat"] * uu, color=C["verm"], lw=1.2, label=f"through origin, $\\hat p$ = {P['p_hat']:.2f}")
ax.fill_between(uu, P["ci_lo"] * uu, P["ci_hi"] * uu, color=C["verm"], alpha=0.35, lw=0)
ax.plot(uu, P["int_a"] + P["int_slope"] * uu, color=C["blue"], lw=1.0, ls="--",
        label=f"with intercept: {P['int_a']:.3f} + {P['int_slope']:.2f}$u$")
ax.set_xlim(0, umax)
ax.set_ylim(-0.1, 1.3)
ax.set_xlabel("$u = \\ln(1+\\Delta/E_{\\mathrm{P}})$")
ax.set_ylabel("$y = \\ln[(\\bar\\varepsilon_{\\mathrm{O}}-1)/(\\bar\\varepsilon_{\\mathrm{M}}-1)]$")
ax.legend(loc="upper left", fontsize=7, handlelength=1.5)
n_out = int(((pts.u.astype(float) > umax) | (pts.y.astype(float) > 1.3) | (pts.y.astype(float) < -0.1)).sum())
ax.text(0.98, 0.03, f"$P_{{\\mathrm{{L}}}}$, n = {len(pts)} ({n_out} outside axes)", transform=ax.transAxes,
        ha="right", fontsize=7)
panel(ax, "a", x=-0.22)
ax = axs[1]
q = d[d.panel == "b"]
for s, col, mk, off in (("P_L", C["verm"], "o", -0.08), ("P_all", C["grey"], "s", 0.08)):
    z = q[q.series == s].sort_values("quintile")
    x = z.quintile.astype(float) + off
    ax.errorbar(x, z.p_hat.astype(float), yerr=[z.p_hat.astype(float) - z.ci_lo.astype(float),
                                                z.ci_hi.astype(float) - z.p_hat.astype(float)],
                fmt=mk, color=col, ms=3.5, capsize=1.5, lw=0.8, label=f"$P_{{\\mathrm{{{s[2:]}}}}}$")
for k in ("L2", "L3"):
    ax.axhspan(P[f"{k}_lo"], P[f"{k}_hi"], color=BAND[k], alpha=0.18, lw=0)
    ax.text(2.0, 2.12 if k == "L2" else 3.62, k, color=BAND[k], fontsize=7, fontweight="bold", va="center",
            ha="center")
ax.set_xticks([1, 2, 3, 4, 5])
med = q[q.series == "P_L"].sort_values("quintile").EgO_over_EP_median.astype(float)
ax.set_xticklabels([f"Q{i}\n{m:.2f}" for i, m in zip(range(1, 6), med)])
ax.set_xlabel("Quintile of $E_{\\mathrm{g,O}}/E_{\\mathrm{P}}$ (median, $P_{\\mathrm{L}}$)")
ax.set_ylabel("$\\hat p_{\\mathrm{eff}}$ (95% CI)")
ax.legend(loc="upper right", fontsize=7)
panel(ax, "b", x=-0.25)
ax = axs[2]
c = d[d.panel == "c"].c.astype(float)
ax.hist(c, bins=np.linspace(1.0, 1.45, 46), color=C["purple"], alpha=0.85)
for v, lab in ((P["c10"], "$c_{10}$"), (P["c90"], "$c_{90}$")):
    ax.axvline(v, color=C["black"], lw=0.8, ls=":")
    ax.text(v, ax.get_ylim()[1] * 0.95, lab, ha="center", va="bottom", fontsize=7)
ax.set_xlabel("Spectral-spread factor $c$")
ax.set_ylabel("Synthetic cases")
ax.text(0.98, 0.45, "SYNTHETIC\n(PC2)\nn = 18,000", transform=ax.transAxes, ha="right", fontsize=7)
panel(ax, "c", x=-0.3)
save(fig, "fig2_h1")
