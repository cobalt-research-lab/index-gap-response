"""A-38a helper: reduced formula, space group, formation energy and dimensionality of every JARVIS-DFT 3D entry
(full database, not only P_all), for the ground-state check. Writes results/revision/experiment/build/jarvis_all_entries.csv.gz"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
import pandas as pd  # noqa: E402

from pennresp.chem import reduced_formula_from_elements  # noqa: E402
from pennresp.jarvis import _f, load_raw  # noqa: E402

recs = load_raw(ROOT / "data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip")
rows = []
for d in recs:
    try:
        f = reduced_formula_from_elements(d["atoms"]["elements"])
    except Exception:
        continue
    rows.append({"jid": d.get("jid"), "formula": f, "spg": d.get("spg_number"),
                 "E_form": _f(d.get("formation_energy_peratom")), "dim": d.get("dimensionality"),
                 "icsd": str(d.get("icsd", "")).strip()})
del recs
out = ROOT / "results/revision/experiment/build/jarvis_all_entries.csv.gz"
pd.DataFrame(rows).to_csv(out, index=False)
print(len(rows), out)
