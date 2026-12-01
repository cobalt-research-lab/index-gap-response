"""Fig. 1: material population. Reads only results/figure_source_data/fig1_dataset.csv."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from style import C, DOUBLE, MM, SRC, panel, plt, save

d = pd.read_csv(os.path.join(SRC, "fig1_dataset.csv"))
fig = plt.figure(figsize=(DOUBLE, 110 * MM))
ax = fig.add_axes([0.36, 0.62, 0.56, 0.36])
fl = d[d.panel == "a"]
NICE = ["All JARVIS-DFT 3D entries", "I1: both gaps and both permittivity tensors",
        "I2: 3D-bulk or intercalated-ion label", "I3: non-magnetic (|m| < 0.05 $\\mu_{\\mathrm{B}}$)",
        "I4: no f-block or noble-gas element", "I5: $E_{\\mathrm{g,O}} \\geq$ 0.1 eV", "I6: $\\Delta \\geq$ 0.05 eV",
        "I7: 1 < every $\\varepsilon$ component < 100", "I8: all elements in valence table"]
labels = NICE
y = np.arange(len(fl))[::-1]
ax.barh(y, fl.value, color=C["blue"], height=0.6)
for yi, v in zip(y, fl.value):
    ax.text(v * 1.08, yi, f"{int(v):,}", va="center", fontsize=8)
ax.set_xscale("log")
ax.set_yticks(y)
ax.set_yticklabels(labels)
ax.set_xlim(1e3, 4e5)
ax.set_xlabel("Entries remaining")
panel(ax, "a", x=-0.62)
spec = [("b", "Eg_O", "OptB88vdW gap $E_{\\mathrm{g,O}}$ (eV)", np.linspace(0, 12, 49), False),
        ("c", "Delta", "Gap change $\\Delta$ (eV)", np.linspace(0, 8, 41), False),
        ("d", "eps_O", "OptB88vdW permittivity $\\bar\\varepsilon_{\\mathrm{O}}$", np.logspace(0, 2, 41), True)]
for i, (p, lab, xl, bins, logx) in enumerate(spec):
    a = fig.add_axes([0.07 + 0.325 * i, 0.08, 0.25, 0.36])
    for s, col, nm in (("P_all", C["grey"], "$P_{\\mathrm{all}}$ (n = 4,468)"), ("P_L", C["verm"], "$P_{\\mathrm{L}}$ (n = 861)")):
        v = d[(d.panel == p) & (d.series == s)].value
        a.hist(v, bins=bins, color=col, alpha=0.75 if s == "P_all" else 0.9, histtype="stepfilled" if s == "P_all" else "step",
               lw=1.2, label=nm)
    if logx:
        a.set_xscale("log")
    a.set_xlabel(xl)
    a.set_ylabel("Entries")
    panel(a, p, x=-0.32, y=1.06)
    if i == 0:
        a.legend(loc="upper right", fontsize=7, handlelength=1.2)
save(fig, "fig1_dataset")
