"""POST-HOC EXPLORATORY analyses of the experimental arm (AMENDMENTS A-22, A-23). Not confirmatory.

E1  polymorph re-assignment from general crystallographic knowledge (AI-assigned; every entry needs human checking)
E2  WDD window lower limit 1.0 eV instead of the frozen 0.5 eV (avoid infrared-phonon curvature that rejects many
    wide-gap crystals under the R^2 >= 0.98 rule)
E3  E1 + E2
E4  with-intercept companions of p_exp (descriptive)
Usage: .venv/bin/python -I scripts/exploratory_experimental.py results/raw/run_<UTC>
"""
import datetime as dt
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp import analysis, experimental  # noqa: E402
from pennresp.stats import ols_intercept  # noqa: E402

RUN = os.path.abspath(sys.argv[1])
CFG = json.load(open(os.path.join(ROOT, "config", "study_config.json")))
ts = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
OUT = os.path.join(ROOT, "results", "raw", f"exploratory_experimental_{ts}")
os.makedirs(OUT)

# AI-assigned ambient-pressure polymorphs (space-group numbers) for matched materials whose v1.0 rule picked a
# different polymorph. Source: general crystallographic knowledge of the AI agent; NOT verified by a human.
POLYMORPH_OVERRIDE = {
    "BN": ({194}, "data are h-BN (o/e rays); v1.0 matched cubic BN"),
    "ClNa": ({225}, "NaCl is rock salt; v1.0 matched CsCl-type"),
    "FK": ({225}, "KF is rock salt; v1.0 matched CsCl-type"),
    "FRb": ({225}, "RbF is rock salt; v1.0 matched CsCl-type"),
    "ILi": ({225}, "LiI is rock salt; v1.0 matched a P1 entry"),
    "INa": ({225}, "NaI is rock salt; v1.0 matched a P6_3/mmc entry"),
    "CdSe": ({186}, "o/e data imply wurtzite; v1.0 matched a monoclinic entry"),
    "O2Ti": ({136}, "Devore 1951 measured rutile; v1.0 matched Pbcn (spg 60)"),
    "O3Sc2": ({206}, "Sc2O3 is cubic bixbyite"),
    "O3Y2": ({206}, "Y2O3 is cubic bixbyite"),
    "ILiO3": ({173}, "alpha-LiIO3 is hexagonal P6_3"),
    "MoO3": ({62}, "alpha-MoO3 is orthorhombic Pbnm"),
}
UNCERTAIN_KEPT = {"F2Pb": "alpha (Pnma) vs beta (Fm-3m) PbF2 not determinable from page text",
                  "GeS2": "ambient GeS2 polymorph vs JARVIS spg 122 uncertain"}

t = pd.read_csv(os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
P_all = t[t["pop__P_all"].astype(bool)]
bands = {k: tuple(v) for k, v in json.load(open(os.path.join(RUN, "02_controls_calibration",
                                                              "calibrated_bands.json")))["bands"].items()}
pL = json.load(open(os.path.join(RUN, "04_h1", "h1.json")))["p_hat"]
mb = experimental.matbench_gaps(os.path.join(ROOT, CFG["inputs"]["matbench"]["path"]))
pages = experimental.page_table(os.path.join(ROOT, CFG["inputs"]["rii"]["path"]), v11=True)

variants = {"E0_v1.1_primary_rerun": dict(),
            "E1_polymorph_override": dict(spg_override={k: v[0] for k, v in POLYMORPH_OVERRIDE.items()}),
            "E2_window_Elo_1.0eV": dict(e_lo_floor=1.0),
            "E3_override_and_Elo_1.0eV": dict(spg_override={k: v[0] for k, v in POLYMORPH_OVERRIDE.items()},
                                              e_lo_floor=1.0)}
rows = []
for name, kw in variants.items():
    pr, un, mats = experimental.match_and_extract(pages, P_all, v11=True, **kw)
    e = mats.merge(P_all[["jid", "eps_O", "eps_M", "Eg_O", "Eg_M", "E_P", "u", "y", "hbar_wp_A", "family",
                          "is_light"]], on="jid", how="left").merge(mb, on="formula", how="left")
    e.loc[~(e["Eg_V1"] > 0), "Eg_V1"] = np.nan
    out, bdf, e2 = analysis.h5(P_all, e, pL, bands)
    bl, _ = analysis.baselines(e2, pL)
    e2.to_csv(os.path.join(OUT, f"{name}_matches.csv"), index=False)
    bl.to_csv(os.path.join(OUT, f"{name}_baselines.csv"), index=False)
    a, b, _ = ols_intercept(e2["u_V2"].values, e2["y_exp"].values)
    am, bm, _ = ols_intercept(e2["u"].values, e2["y"].values)
    rows.append({"variant": name, "label": "POST-HOC EXPLORATORY" if name != "E0_v1.1_primary_rerun" else "rerun of primary",
                 "n_materials": out["n_exp"], "p_exp_V2": out["point"]["p_exp_V2"],
                 "p_exp_V2_lo": out["ci95"]["p_exp_V2"][0], "p_exp_V2_hi": out["ci95"]["p_exp_V2"][1],
                 "diff_V2": out["point"]["diff_V2"], "diff_lo": out["ci95"]["diff_V2"][0],
                 "diff_hi": out["ci95"]["diff_V2"][1], "p_eff_MBJ_on_Pexp": out["point"]["p_eff_MBJ_on_Pexp"],
                 "p_eff_MBJ_lo": out["ci95"]["p_eff_MBJ_on_Pexp"][0], "p_eff_MBJ_hi": out["ci95"]["p_eff_MBJ_on_Pexp"][1],
                 "n_V1": out["n_V1"], "p_exp_V1": out["point"]["p_exp_V1"], "p_exp_V1_lo": out["ci95"]["p_exp_V1"][0],
                 "p_exp_V1_hi": out["ci95"]["p_exp_V1"][1], "rule_outcome": analysis.decide_h5(out, bands),
                 "E4_with_intercept_exp_slope": b, "E4_with_intercept_exp_a": a,
                 "E4_with_intercept_MBJ_slope_on_Pexp": bm, "E4_with_intercept_MBJ_a_on_Pexp": am,
                 "MdARE_B2_MBJ": float(bl.loc[bl.baseline == "B2_raw_MBJ", "MdARE_pct"].iloc[0]),
                 "MdARE_B4_p2": float(bl.loc[bl.baseline == "B4_OPT_penn_p2", "MdARE_pct"].iloc[0]),
                 "MdARE_B5_p1": float(bl.loc[bl.baseline == "B5_OPT_penn_p1", "MdARE_pct"].iloc[0])})
    print(name, rows[-1])
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "exploratory_h5_variants.csv"), index=False)
pd.DataFrame([{"formula": k, "override_spg": sorted(v[0]), "reason": v[1], "status": "AI-assigned, needs human check"}
              for k, v in POLYMORPH_OVERRIDE.items()] +
             [{"formula": k, "override_spg": "", "reason": v, "status": "uncertain, kept as matched"}
              for k, v in UNCERTAIN_KEPT.items()]).to_csv(os.path.join(OUT, "polymorph_overrides.csv"), index=False)
print("output:", OUT)
