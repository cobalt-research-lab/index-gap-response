"""Supplementary Fig. 3: experimental-arm variants (v1.0 literal, v1.1 primary, post-hoc E1-E3). Reads only figS3_h5_variants.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import BAND, C, MM, SINGLE, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "figS3_h5_variants.csv"))
rows = [("v1.0 literal", d.v10_n.iloc[0], d.v10_p_exp.iloc[0], d.v10_lo.iloc[0], d.v10_hi.iloc[0],
         (d.v10_mbj.iloc[0], d.v10_mbj_lo.iloc[0], d.v10_mbj_hi.iloc[0]))]
names = {"E0_v1.1_primary_rerun": "v1.1 primary", "E1_polymorph_override": "E1 polymorph re-assigned*",
         "E2_window_Elo_1.0eV": "E2 window from 1.0 eV*", "E3_override_and_Elo_1.0eV": "E3 = E1 + E2*"}
for _, r in d.iterrows():
    rows.append((names[r.variant], r.n_materials, r.p_exp_V2, r.p_exp_V2_lo, r.p_exp_V2_hi,
                 (r.p_eff_MBJ_on_Pexp, r.p_eff_MBJ_lo, r.p_eff_MBJ_hi)))
fig, ax = plt.subplots(figsize=(SINGLE * 1.35, 62 * MM))
for k in ("L1", "L2"):
    ax.axvspan(d[f"{k}_lo"].iloc[0], d[f"{k}_hi"].iloc[0], color=BAND[k], alpha=0.2, lw=0)
    ax.text((d[f"{k}_lo"].iloc[0] + d[f"{k}_hi"].iloc[0]) / 2, len(rows) - 0.35, k, ha="center", fontsize=7,
            color=BAND[k], fontweight="bold")
y = np.arange(len(rows))[::-1].astype(float)
for yi, (lab, n, e, lo, hi, m) in zip(y, rows):
    ax.errorbar(e, yi + 0.12, xerr=[[e - lo], [hi - e]], fmt="D", color=C["black"], ms=3.5, capsize=2, lw=0.9,
                label="OPT→experiment" if yi == y[0] else None)
    if m is not None:
        ax.errorbar(m[0], yi - 0.12, xerr=[[m[0] - m[1]], [m[2] - m[0]]], fmt="o", color=C["blue"], ms=3, capsize=2,
                    lw=0.9, label="OPT→MBJ, same crystals" if yi == y[0] else None)
ax.set_yticks(y)
ax.set_yticklabels([f"{r[0]} (n = {int(r[1])})" for r in rows], fontsize=7)
ax.set_xlim(0.9, 2.8)
ax.set_ylim(-0.6, len(rows) - 0.1)
ax.set_xlabel("Effective exponent, $E_{\\mathrm{ref}}$ = MBJ gap (95% CI)")
ax.legend(loc="lower right", fontsize=6.5)
ax.set_xlim(0.9, 3.4)
save(fig, "figS3_h5_variants")
