"""Programmatic code-audit checks of src/pennresp against the frozen protocol text (v1.2 audit; reads src/).

Usage: .venv/bin/python -I scripts/verify/code_audit_checks.py results/raw/run_<UTC> results/raw/verify_<UTC>
Writes <verify>/code_audit_checks.json and prints a summary.
"""
import json
import math
import os
import re
import sys
import tarfile

import numpy as np
import pandas as pd
import yaml
from scipy import constants as sc

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))
from pennresp import constants as K  # noqa: E402
from pennresp import physics, stats  # noqa: E402
from pennresp.experimental import page_table  # noqa: E402
from pennresp.stats import ClusterIndex, ols_origin, pct_ci, rng_for  # noqa: E402

RUN, VER = (os.path.abspath(a) for a in sys.argv[1:3])
out = {}

# 1. valence table: parse Table 1 from the frozen MATHEMATICAL_FORMULATION.md itself
txt = open(os.path.join(ROOT, "research", "MATHEMATICAL_FORMULATION.md")).read()
t1 = txt[txt.index("Table 1 (convention A"):txt.index("Convention B")]
parsed = {}
for el, v in re.findall(r"\b([A-Z][a-z]?) (\d+)\b", t1):
    parsed[el] = int(v)
# prose statements "group 11 = 1 (Cu, Ag, Au)", "group 12 = 2 (Zn, Cd, Hg)", "Rb, Cs 1; Sr, Ba 2"
for v, els in re.findall(r"= (\d+) \(([A-Z][a-z]?(?:, [A-Z][a-z]?)+)\)", t1):
    for el in els.split(", "):
        parsed[el] = int(v)
for a, b, v in re.findall(r"\b([A-Z][a-z]?), ([A-Z][a-z]?) (\d+)\b", t1):
    parsed[a] = parsed[b] = int(v)
diff = {e: (parsed.get(e), K.VALENCE_A.get(e)) for e in set(parsed) | set(K.VALENCE_A)
        if parsed.get(e) != K.VALENCE_A.get(e)}
fb_text = re.search(r"add 10 for every atom of ([^(]+)\(", txt).group(1)
fb = set(re.findall(r"[A-Z][a-z]?", fb_text))
out["valence_table"] = {"n_elements_text": len(parsed), "n_elements_code": len(K.VALENCE_A),
                        "differences": {k: list(v) for k, v in diff.items()},
                        "filled_d_text_equals_code": fb == K.FILLED_D,
                        "convB_is_A_plus_10": all(K.VALENCE_B[e] == K.VALENCE_A[e] + (10 if e in fb else 0)
                                                  for e in K.VALENCE_A)}

# 2. plasma constant
codata = sc.hbar * math.sqrt(1e30 * sc.e ** 2 / (sc.epsilon_0 * sc.m_e)) / sc.e
out["plasma_constant"] = {"code": K.HBAR_WP_CONST, "CODATA2022": codata, "rel_diff": codata / K.HBAR_WP_CONST - 1,
                          "Si_code": float(physics.plasma_energy(32, 5.431 ** 3)),
                          "Si_CODATA": codata * math.sqrt(32 / 5.431 ** 3)}

# 3. per-entry agreement of the pipeline table with the independent table
pt = pd.read_csv(os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
pt = pt[pt["pop__P_all"]]
it = pd.read_csv(os.path.join(VER, "independent_P_all.csv.gz"))
m = pt.merge(it, on="jid", suffixes=("", "_ind"))
out["per_entry"] = {"n_merged": len(m), "formula_equal": int((m["formula"] == m["formula_ind"]).sum()),
                    "family_equal": int((m["family"] == m["family_ind"]).sum()),
                    "max_abs_diff_E_P": float((m["E_P"] - m["EP"]).abs().max()),
                    "max_abs_diff_u": float((m["u"] - m["u_ind"]).abs().max()),
                    "max_abs_diff_y": float((m["y"] - m["y_ind"]).abs().max()),
                    "max_abs_diff_u_B": float((m["u_B"] - m["uB"]).abs().max())}

# 4. bootstrap p-values and Holm against brute-force definitions
s = np.array([-0.1, 0.2, 0.3, 0.5, 0.7])
ok = [abs(stats.boot_p_greater(s) - (1 + 1) / 6) < 1e-15, abs(stats.boot_p_less(s) - (1 + 4) / 6) < 1e-15,
      abs(stats.boot_p_two_sided(s) - min(1, 2 * min(2 / 6, 5 / 6))) < 1e-15]
rng = np.random.default_rng(5)
for _ in range(200):
    pv = dict(zip("abcd", rng.uniform(0, 0.2, 4)))
    srt = sorted(pv, key=pv.get)
    ref, run_max = {}, 0
    for i, k in enumerate(srt):
        run_max = max(run_max, min(1, (4 - i) * pv[k]))
        ref[k] = run_max
    ok.append(all(abs(stats.holm(pv)[k] - ref[k]) < 1e-15 for k in pv))
out["pvalues_holm_ok"] = all(ok)
d = json.load(open(os.path.join(RUN, "08_summary", "decisions.json")))
out["holm_reported"] = d["holm_p"]
out["min_attainable_p_B4000"] = 1 / 4001

# 5. WDD extrapolation recovers a single-oscillator (Wemple-DiDomenico) dispersion exactly
E0, Ed = 6.0, 20.0
E = np.linspace(0.5, 3.0, 20)
n = np.sqrt(1 + E0 * Ed / (E0 ** 2 - E ** 2))
fit = physics.wdd_fit(E, n)
out["wdd_single_oscillator"] = {"eps_true": 1 + Ed / E0, "eps_fit": fit["eps_static"], "r2": fit["r2"]}

# 6. H5 ratio CI: pipeline holds p_L fixed; recompute with p_L re-estimated in the SAME bootstrap stream
P_all = pt.copy()
ci = ClusterIndex(P_all["formula"].values)
rngh = rng_for("H5_joint")
e = pd.read_csv(os.path.join(RUN, "06_experimental_h5", "experimental_matches.csv"))
eV2 = {f: g for f, g in e.groupby("formula")}
pL_hat = json.load(open(os.path.join(RUN, "04_h1", "h1.json")))["p_hat"]
r_fixed, r_res, nan_v1 = [], [], 0
for i in range(4000):
    idx, pick = ci.draw(rngh, return_picks=True)
    dd = P_all.iloc[idx]
    parts = [eV2[f] for f in ci.labels[pick] if f in eV2]
    ee = pd.concat(parts) if parts else e.iloc[:0]
    p2 = ols_origin(ee["u_V2"], ee["y_exp"]) if len(ee) >= 3 else np.nan
    e1 = ee[np.isfinite(ee["u_V1"])]
    nan_v1 += int(len(e1) < 3)
    L = dd[dd["is_light"]]
    r_fixed.append(pL_hat / p2)
    r_res.append(ols_origin(L["u"], L["y"]) / p2)
out["h5_ratio_ci"] = {"fixed_pL_as_pipeline": pct_ci(r_fixed), "pL_resampled": pct_ci(r_res),
                      "point": pL_hat / json.load(open(os.path.join(RUN, "06_experimental_h5", "h5.json")))
                      ["point"]["p_exp_V2"], "n_resamples_V1_lt3_dropped": nan_v1}

# 7. text-rule artefacts in the experimental screen (counts only; no rule changed)
cfg = json.load(open(os.path.join(ROOT, "config", "study_config.json")))
pg = page_table(os.path.join(ROOT, cfg["inputs"]["rii"]["path"]), v11=True)


def words_hit(row):
    t = (row["page"] + " " + row["page_name"]).lower() + " " + str(row["comments"]).lower()
    return [w for w in K.RII_BAD_PAGE if w in t]


pg["bad_words"] = pg.apply(words_hit, axis=1)
other_excl = pg["excl_divider"] | pg["excl_temperature"] | pg["excl_carbon_not_diamond"] | pg["excl_no_formula"] \
    | pg["flag_data_path_mismatch"] | pg["flag_computed_divider"]


def only_within(row):
    t = (row["page"] + " " + row["page_name"]).lower() + " " + str(row["comments"]).lower()
    t2 = re.sub(r"within", "", t)
    return row["bad_words"] == ["thin"] and "thin" not in t2


pg["only_within"] = pg.apply(only_within, axis=1)
out["thin_matches_within_only"] = {"n_pages": int(pg["only_within"].sum()),
                                   "n_pages_not_excluded_otherwise": int((pg["only_within"] & ~other_excl).sum()),
                                   "pages": [f"{b}/{q}" for b, q in pg.loc[pg["only_within"] & ~other_excl,
                                                                                 ["book", "page"]].values]}
# CONDITIONS keys with misspelled temperature
tf = tarfile.open(os.path.join(ROOT, cfg["inputs"]["rii"]["path"]))
typo = []
for mb in tf.getmembers():
    if "/database/data/main/" in mb.name and mb.name.endswith(".yml"):
        doc = yaml.safe_load(tf.extractfile(mb).read().decode()) or {}
        cond = doc.get("CONDITIONS") or {}
        bad = [k for k in cond if k != "temperature" and k.startswith("te")]
        if bad:
            typo.append((mb.name.split("database/data/")[1], bad, [cond[k] for k in bad]))
out["conditions_temperature_typos"] = typo
greek = pg[pg["page"].str.contains("-[αβγ]$", regex=True)]
out["greek_suffix_pages_main_shelf"] = int(len(greek))
json.dump(out, open(os.path.join(VER, "code_audit_checks.json"), "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
