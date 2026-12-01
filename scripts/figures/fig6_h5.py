"""Fig. 6: experimental transfer (H5) and baselines. Reads only fig6_h5.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import BAND, C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig6_h5.csv"))
fig = plt.figure(figsize=(DOUBLE, 118 * MM))
axs = [fig.add_axes([0.08, 0.50, 0.36, 0.46]), fig.add_axes([0.62, 0.50, 0.35, 0.46]),
       fig.add_axes([0.30, 0.07, 0.67, 0.30])]
ax = axs[0]
a = d[d.panel == "a"]
for col, lab, mk, c in (("n_B1_raw_OPT", "OPT (B1)", "v", C["grey"]), ("n_B2_raw_MBJ", "MBJ (B2)", "o", C["blue"]),
                        ("n_B4_OPT_penn_p2", "OPT + Penn $p$=2 (B4)", "s", C["green"]),
                        ("n_B5_OPT_penn_p1", "OPT + Penn $p$=1 (B5)", "^", C["orange"])):
    ax.scatter(a.n_exp, a[col], s=9, marker=mk, facecolor="none", edgecolor=c, lw=0.7, label=lab)
lim = [1.2, 3.9]
ax.plot(lim, lim, color="k", lw=0.6)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(lim)
ax.set_ylim(lim)
tk = [1.5, 2, 2.5, 3, 3.5]
ax.set_xticks(tk)
ax.set_xticklabels([str(t) for t in tk])
ax.set_yticks(tk)
ax.set_yticklabels([str(t) for t in tk])
ax.minorticks_off()
ax.set_xlabel("Experimental $n_\\infty$ (refractiveindex.info)")
ax.set_ylabel("Predicted $n_\\infty$")
ax.legend(loc="lower right", fontsize=6.5, handletextpad=0.2)
ax.text(0.03, 0.97, f"n = {len(a)} crystals", transform=ax.transAxes, ha="left", va="top", fontsize=7)
panel(ax, "a", x=-0.2)
ax = axs[1]
b = d[d.panel == "b"]
names = {"B1_raw_OPT": "B1 OPT", "B2_raw_MBJ": "B2 MBJ", "B3_OPT_penn_pL": "B3 Penn $\\hat p_{\\mathrm{L}}$",
         "B4_OPT_penn_p2": "B4 Penn $p$=2", "B5_OPT_penn_p1": "B5 Penn $p$=1", "B6_Moss_95eV": "B6 Moss"}
y = np.arange(len(b))[::-1]
ax.barh(y, b.MdARE_pct, color=[C["grey"], C["blue"], C["verm"], C["green"], C["orange"], C["purple"]], height=0.6, alpha=0.85)
ax.errorbar(b.MdARE_pct, y, xerr=[b.MdARE_pct - b.ci_lo, b.ci_hi - b.MdARE_pct], fmt="none", color="k", capsize=2, lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([names[x] for x in b.baseline])
ax.set_xlabel("Median absolute relative error of $n$ (%)")
panel(ax, "b", x=-0.33)
ax = axs[2]
c = d[d.panel == "c"]
bands = d[d.panel == "bands"].set_index("series")
for k in ("L1", "L2", "L3"):
    ax.axvspan(bands.loc[k, "lo"], bands.loc[k, "hi"], color=BAND[k], alpha=0.2, lw=0)
    ax.text((bands.loc[k, "lo"] + bands.loc[k, "hi"]) / 2, len(c) - 0.35, k, ha="center", fontsize=7, color=BAND[k],
            fontweight="bold")
y = np.arange(len(c))[::-1]
cols = [C["verm"], C["grey"], C["blue"], C["black"], C["black"]]
mks = ["o", "o", "o", "D", "D"]
for yi, (_, r), col, mk in zip(y, c.iterrows(), cols, mks):
    ax.errorbar(r.est, yi, xerr=[[r.est - r.lo], [r.hi - r.est]], fmt=mk, color=col, ms=3.5, capsize=2, lw=0.9)
    ax.text(r.hi + 0.04, yi, f"{r.est:.2f} [{r.lo:.2f}, {r.hi:.2f}]", va="center", fontsize=6.5, color=C["grey"])
base = ["OPT→MBJ, $P_{\\mathrm{L}}$", "OPT→MBJ, $P_{\\mathrm{all}}$", "OPT→MBJ, matched crystals",
        "OPT→experiment, $E_{\\mathrm{ref}}$ = MBJ gap", "OPT→experiment, $E_{\\mathrm{ref}}$ = expt. gap"]
lab = [f"{b} (n = {int(n):,})" for b, n in zip(base, c.n)]
ax.set_yticks(y)
ax.set_yticklabels(lab)
ax.set_xlim(0.8, 3.6)
ax.set_ylim(-0.6, len(c) + 0.1)
ax.set_xlabel("Effective exponent (95% CI)")
panel(ax, "c", x=-0.42)
save(fig, "fig6_h5")
