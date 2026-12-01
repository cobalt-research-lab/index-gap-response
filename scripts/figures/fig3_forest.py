"""Fig. 3: effective exponent across specifications and subsets. Reads only fig3_forest.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import BAND, C, MM, SINGLE, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig3_forest.csv"))
NAMES = {"main_P_L": "Primary: $P_{\\mathrm{L}}$", "main_P_all": "$P_{\\mathrm{all}}$",
         "S1_per_component_P_L": "S1 tensor components", "S2_drop_intercalated_P_L": "S2 3D-bulk label only",
         "S3_add_2Dbulk_P_L": "S3 + 2D-bulk", "S4_ICSD_P_L": "S4 ICSD-tagged", "S5_one_per_formula_P_L": "S5 one per formula",
         "S6_Delta_ge_0.5_P_L": "S6 $\\Delta \\geq$ 0.5 eV", "S6_EgO_ge_1.0_P_L": "S6 $E_{\\mathrm{g,O}} \\geq$ 1 eV",
         "S7_DFPT_subset_IPA_P_L": "S7 DFPT subset (IPA)", "S7_EP_from_DFPT_P_L": "S7 $E_{\\mathrm{P}}$ from DFPT",
         "S7_covariate_lnDFPT_over_IPA_P_L": "S7 local-field covariate", "S8_TheilSen_P_L": "S8 Theil–Sen",
         "S8_Huber_P_L": "S8 Huber", "S9_drop_K_Ca_P_L": "S9 without K, Ca", "S10_eps_le_20_P_L": "S10 $\\bar\\varepsilon \\leq$ 20",
         "S13_with_intercept_P_L": "S13 with intercept", "V_H1_without_Pexp_jids_P_L": "without $P_{\\mathrm{exp}}$ entries",
         "desc_P_F_convA": "$P_{\\mathrm{F}}$, convention A (H4)", "desc_P_F_convB": "$P_{\\mathrm{F}}$, convention B (H4)",
         "desc_P_TM": "$P_{\\mathrm{TM}}$ (descriptive)"}
FAM = {"chalcogenide": "chalcogenides", "fluoride": "fluorides", "mixed_anion": "mixed-anion", "other": "other",
       "other_halide": "Cl/Br/I halides", "oxide": "oxides", "pnictide": "pnictides"}
labels = []
for a in d.analysis:
    if a.startswith("desc_family_"):
        labels.append("$P_{\\mathrm{all}}$ " + FAM[a[len("desc_family_"):-len("_P_all")]])
    else:
        labels.append(NAMES[a])
fig, ax = plt.subplots(figsize=(SINGLE * 1.25, 125 * MM))
y = np.arange(len(d))[::-1].astype(float)
groups = [0, 2, 18, 21]
for k in ("L1", "L2", "L3"):
    ax.axvspan(d[f"band_{k}_lo"].iloc[0], d[f"band_{k}_hi"].iloc[0], color=BAND[k], alpha=0.2, lw=0)
    ax.text((d[f"band_{k}_lo"].iloc[0] + d[f"band_{k}_hi"].iloc[0]) / 2, len(d) - 0.2, k, ha="center", fontsize=7,
            color=BAND[k], fontweight="bold")
cols = [C["verm"] if a == "main_P_L" else (C["blue"] if a.startswith(("S", "V", "main")) else C["black"]) for a in d.analysis]
for yi, (_, r), col in zip(y, d.iterrows(), cols):
    ax.plot([r.ci_lo, r.ci_hi], [yi, yi], color=col, lw=1.0)
    ax.plot(r.p_hat, yi, "o", color=col, ms=3.2)
    ax.text(4.02, yi, f"{int(r.n):,}", va="center", fontsize=6.5, color=C["grey"])
ax.text(4.02, len(d) - 0.2, "n", fontsize=7, color=C["grey"])
for g in (2, 18, 21):
    ax.axhline(len(d) - g - 0.5, color=C["grey"], lw=0.4, ls="-")
ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=7)
ax.set_xlim(0.8, 4.0)
ax.set_ylim(-0.8, len(d) + 0.4)
ax.set_xlabel("Effective Penn exponent $\\hat p_{\\mathrm{eff}}$ (95% cluster-bootstrap CI)")
save(fig, "fig3_forest")
