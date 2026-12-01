"""Supplementary Fig. 1: controls. Reads only figS1_controls.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "figS1_controls.csv"))
fig, axs = plt.subplots(2, 2, figsize=(DOUBLE, 115 * MM), gridspec_kw={"hspace": 0.55, "wspace": 0.38})
ax = axs[0, 0]
for nm, col in (("P_L", C["verm"]), ("P_all", C["grey"])):
    v = d[(d.panel == "a") & (d.series == nm)].value
    ax.hist(v, bins=40, color=col, alpha=0.7, label=f"permuted, $P_{{\\mathrm{{{nm[2:]}}}}}$")
    real = float(d[(d.panel == "a_real") & (d.series == nm)].value.iloc[0])
    ax.axvline(real, color=col, lw=1.2, ls="--")
    ax.text(real, ax.get_ylim()[1] * 0.9, f" real\n {real:.3f}", color=col, fontsize=7, va="top")
ax.set_xlabel("Uncentred $R^2$ of Eq. (1)")
ax.set_ylabel("Permutations (of 1,000)")
ax.legend(loc="center", bbox_to_anchor=(0.5, 0.45), fontsize=7)
panel(ax, "a", x=-0.2)
ax = axs[0, 1]
bins = np.linspace(-0.6, 1.2, 46)
v = d[d.panel == "b_ref"].value
ax.hist(v, bins=bins, color=C["grey"], alpha=0.5, density=True, label=f"$P_{{\\mathrm{{L}}}}$ (n = {len(v)})")
v = d[d.panel == "b"].value
ax.hist(v, bins=bins, color=C["purple"], alpha=0.8, density=True, histtype="step", lw=1.3,
        label=f"placebo, $0\\leq\\Delta<0.05$ eV (n = {len(v)})")
ax.axvspan(-0.02, 0.02, color=C["green"], alpha=0.3, lw=0, label="NC2 pass region $|y|<0.02$")
ax.set_xlabel("$y = \\ln[(\\bar\\varepsilon_{\\mathrm{O}}-1)/(\\bar\\varepsilon_{\\mathrm{M}}-1)]$")
ax.set_ylabel("Density")
ax.set_ylim(0, 8.5)
ax.legend(loc="upper right", fontsize=6.5)
panel(ax, "b", x=-0.2)
ax = axs[1, 0]
c = d[d.panel == "c"]
for i, (s, col) in enumerate((("p=1", C["sky"]), ("p=2", C["green"]), ("p=3", C["orange"]))):
    v = c[c.series == s].value
    ax.hist(v, bins=40, color=col, alpha=0.6, label=f"true $p$ = {s[-1]}: mean bias {v.mean():+.4f}")
ax.axvline(0, color="k", lw=0.7)
ax.set_xlabel("$\\hat p - p$ (SYNTHETIC, 500 replicates each)")
ax.set_ylabel("Replicates")
ax.set_ylim(0, 62)
ax.legend(loc="upper left", fontsize=6.5)
panel(ax, "c", x=-0.2)
ax = axs[1, 1]
e = d[d.panel == "d"]
for (lab, g), col, mk in zip(e.groupby("label"), (C["sky"], C["green"], C["orange"]), ("o", "s", "^")):
    sd = g.series.str.replace("sd=", "").astype(float)
    ax.plot(sd, g.value, marker=mk, color=col, label=f"true {lab}", ms=4)
ax.axhspan(0.92, 0.98, color=C["grey"], alpha=0.2, lw=0)
ax.text(0.002, 0.985, "PC1 target 0.92–0.98", fontsize=7, va="bottom")
ax.set_xlabel("SD of valence-count error on $\\ln\\hbar\\omega_{\\mathrm{p}}$ (SYNTHETIC)")
ax.set_ylabel("95% CI coverage")
ax.set_ylim(0.7, 1.0)
ax.legend(loc="lower left", fontsize=7)
panel(ax, "d", x=-0.22)
save(fig, "figS1_controls")
