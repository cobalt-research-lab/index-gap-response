"""Collate run outputs into results/tables/*.csv, results/figure_source_data/*.csv and results/key_numbers.json.

Usage: .venv/bin/python -I scripts/collate_results.py
Reads results/PRIMARY_RUN.json (primary v1.1 run, v1.0-literal run, exploratory and pilot folders). Copies numbers
exactly (no rounding); every key number records its source file.
"""
import json
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PR = json.load(open(os.path.join(ROOT, "results", "PRIMARY_RUN.json")))
RUN = os.path.join(ROOT, PR["primary_run"])
RUN10 = os.path.join(ROOT, PR["v1_0_literal_run"])
EXP = os.path.join(ROOT, PR["exploratory_experimental"])
PILOT = os.path.join(ROOT, PR["pilot"])
T = os.path.join(ROOT, "results", "tables")
F = os.path.join(ROOT, "results", "figure_source_data")
os.makedirs(T, exist_ok=True)
os.makedirs(F, exist_ok=True)
KEY = {}


def rel(p):
    return os.path.relpath(p, ROOT)


def key(name, value, src, note=""):
    if isinstance(value, (np.floating, np.integer)):
        value = value.item()
    KEY[name] = {"value": value, "source": rel(src), **({"note": note} if note else {})}


def J(*p):
    path = os.path.join(*p)
    return json.load(open(path)), path


tab = pd.read_csv(os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
pops = {c[5:]: tab[c].astype(bool) for c in tab.columns if c.startswith("pop__")}

# ---------------------------------------------------------------- inclusion flow + dataset characteristics
flow_p = os.path.join(RUN, "01_build", "inclusion_flow.csv")
shutil.copy(flow_p, os.path.join(T, "inclusion_flow.csv"))
pc, pc_p = J(RUN, "01_build", "population_counts.json")
for k in ("P_all", "P_L", "P_F", "P_TM", "P_placebo", "P_ICSD", "P_DFPT"):
    key(f"n_{k}", pc[k]["n"], pc_p)
    key(f"n_formulas_{k}", pc[k]["n_formulas"], pc_p)
key("n_Delta_negative_excluded", pc["Delta_negative_after_I5"], pc_p)
em = pd.read_csv(os.path.join(RUN, "06_experimental_h5", "experimental_matches.csv"))


def describe(d, name):
    row = {"population": name, "n_entries": len(d), "n_formulas": d["formula"].nunique()}
    for c, lab in (("Eg_O", "Eg_OPT_eV"), ("Eg_M", "Eg_MBJ_eV"), ("Delta", "Delta_eV"), ("eps_O", "eps_OPT"),
                   ("eps_M", "eps_MBJ"), ("hbar_wp_A", "hbar_wp_eV"), ("E_P", "E_Penn_eV"), ("u", "u"), ("y", "y")):
        q = d[c].quantile([0.25, 0.5, 0.75]).values
        row[f"{lab}_median"] = q[1]
        row[f"{lab}_q25"] = q[0]
        row[f"{lab}_q75"] = q[2]
    return row


rows = [describe(tab[pops[k]], k) for k in ("P_all", "P_L", "P_F", "P_TM", "P_placebo")]
rows.append(describe(tab[tab["jid"].isin(em["jid"])], "P_exp (v1.1)"))
for fam in sorted(tab.loc[pops["P_all"], "family"].unique()):
    rows.append(describe(tab[pops["P_all"] & (tab["family"] == fam)], f"P_all family={fam}"))
dc = pd.DataFrame(rows)
dc.to_csv(os.path.join(T, "dataset_characteristics.csv"), index=False)
fam_L = tab[pops["P_L"]]["family"].value_counts().to_dict()
dim_L = tab[pops["P_L"]]["dim_class"].value_counts().to_dict()
key("P_L_family_counts", fam_L, os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
key("P_L_dimensionality_counts", dim_L, os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
key("P_all_family_counts", tab[pops["P_all"]]["family"].value_counts().to_dict(),
    os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
for _, r in dc.iloc[:6].iterrows():
    for c in ("Eg_OPT_eV", "Delta_eV", "eps_OPT", "eps_MBJ", "E_Penn_eV", "hbar_wp_eV"):
        key(f"{r['population']}_{c}_median", r[f"{c}_median"], os.path.join(T, "dataset_characteristics.csv"))

# ---------------------------------------------------------------- controls
cal, cal_p = J(ROOT, "results", "calibrated_bands.json")
for k in ("c10", "c90", "c_pooled_median", "single_oscillator_max_abs_error", "si_plasma_energy_eV"):
    key(f"PC2_{k}" if not k.startswith("si") else k, cal[k], cal_p)
for b, v in cal["bands"].items():
    key(f"band_{b}", v, cal_p)
pc1 = pd.read_csv(os.path.join(RUN, "02_controls_calibration", "pc1_summary_SYNTHETIC.csv"))
pc1_p = os.path.join(RUN, "02_controls_calibration", "pc1_summary_SYNTHETIC.csv")
for _, r in pc1.iterrows():
    key(f"PC1_p{int(r.p_true)}_bias", r["bias"], pc1_p)
    key(f"PC1_p{int(r.p_true)}_coverage", r["coverage"], pc1_p)
    key(f"PC1_p{int(r.p_true)}_mean_ci_width", r["mean_ci_width"], pc1_p)
pdiag_p = os.path.join(PILOT, "pc1_diagnostic_SYNTHETIC.csv")
pdiag = pd.read_csv(pdiag_p)
nc23, nc23_p = J(RUN, "03_nc2_nc3", "nc2_nc3.json")
for k, v in nc23["NC2"].items():
    key(f"NC2_{k}", v, nc23_p)
for k, v in nc23["NC3"].items():
    key(f"NC3_{k}", v, nc23_p)
nc1_p = os.path.join(RUN, "07_nc1_sensitivity", "nc1_summary.csv")
nc1 = pd.read_csv(nc1_p)
for _, r in nc1.iterrows():
    for c in ("n", "n_strata", "real_R2", "perm_R2_q99", "perm_R2_median", "perm_p_median", "pass"):
        key(f"NC1_{r['population']}_{c}", r[c], nc1_p)
ctrl = []
for _, r in pc1.iterrows():
    ctrl.append({"control": f"PC1 p={int(r.p_true)} (SYNTHETIC)", "metric": "bias; coverage of 95% CI",
                 "value": f"{r['bias']:.4f}; {r['coverage']:.3f}", "criterion": "|bias|<0.05 and coverage 0.92-0.98",
                 "pass": bool(r["pass"]), "source": rel(pc1_p)})
ctrl.append({"control": "PC2 single-oscillator analytic check (SYNTHETIC)", "metric": "max |p_hat - k|",
             "value": f"{cal['single_oscillator_max_abs_error']:.2e}", "criterion": "< 1e-6",
             "pass": cal["single_oscillator_max_abs_error"] < 1e-6, "source": rel(cal_p)})
ctrl.append({"control": "PC2 calibration (SYNTHETIC)", "metric": "c10; c90",
             "value": f"{cal['c10']:.4f}; {cal['c90']:.4f}", "criterion": "c90 <= 1.5 (else ratio-test fallback)",
             "pass": not cal["fallback_ratio_test"], "source": rel(cal_p)})
ctrl.append({"control": "Plasma-energy constant (Si)", "metric": "hbar*w_p (eV)", "value": f"{cal['si_plasma_energy_eV']:.4f}",
             "criterion": "16.6 +/- 0.1", "pass": cal["si_check_pass"], "source": rel(cal_p)})
for _, r in nc1.iterrows():
    ctrl.append({"control": f"NC1 permutation ({r['population']})", "metric": "real R2 vs 99th pct of permuted R2",
                 "value": f"{r['real_R2']:.4f} vs {r['perm_R2_q99']:.4f}", "criterion": "real > q99",
                 "pass": bool(r["pass"]), "source": rel(nc1_p)})
ctrl.append({"control": "NC2 placebo (0<=Delta<0.05 eV)", "metric": "median |y| [95% CI]",
             "value": f"{nc23['NC2']['median_abs_y']:.4f} [{nc23['NC2']['ci_lo']:.4f}, {nc23['NC2']['ci_hi']:.4f}]",
             "criterion": "< 0.02", "pass": nc23["NC2"]["pass"], "source": rel(nc23_p)})
ctrl.append({"control": "NC3 sign concordance (Delta>=0.3 eV)", "metric": "share y>0", "value": f"{nc23['NC3']['share_y_pos']:.4f}",
             "criterion": "> 0.9", "pass": nc23["NC3"]["pass"], "source": rel(nc23_p)})
pd.DataFrame(ctrl).to_csv(os.path.join(T, "controls.csv"), index=False)

# ---------------------------------------------------------------- confirmatory
h1, h1_p = J(RUN, "04_h1", "h1.json")
for k in ("n", "n_formulas", "p_hat", "ci_lo", "ci_hi", "boot_se", "decision", "with_intercept_a", "with_intercept_slope",
          "r2_uncentred", "spearman_resid_vs_u", "spearman_resid_vs_EgO_over_EP", "n_cooks_gt_4_over_n",
          "theil_sen_origin", "huber_origin"):
    key(f"H1_{k}", h1[k], h1_p)
h24, h24_p = J(RUN, "05_h2_h3_h4", "h2_h3_h4.json")
for k, v in h24["point"].items():
    key(f"H24_{k}", v, h24_p)
    key(f"H24_{k}_ci95", h24["ci95"][k], h24_p)
key("H2_delta_ci90", h24["ci90_delta"], h24_p)
for k in ("n_H3", "n_formulas_H3", "p_H2_two_sided", "p_H3_one_sided_less", "p_H4_IUT", "p_H4_parts",
          "decision_H2", "decision_H3", "decision_H4", "implied_D_PF", "n_P_F", "n_formulas_P_F"):
    key(k, h24[k], h24_p)
h5, h5_p = J(RUN, "06_experimental_h5", "h5.json")
for k, v in h5["point"].items():
    key(f"H5_{k}", v, h5_p)
    key(f"H5_{k}_ci95", h5["ci95"][k], h5_p)
for k in ("n_exp", "n_formulas_exp", "n_V1", "p_H5_one_sided", "p_H5_V1_one_sided", "decision_H5"):
    key(f"H5_{k}", h5[k], h5_p)
key("H5_flow", h5["flow"], h5_p)
h5o, h5o_p = J(RUN10, "06_experimental_h5", "h5.json")
for k in ("p_exp_V2", "diff_V2", "p_eff_MBJ_on_Pexp", "p_exp_V1"):
    key(f"H5_v1.0_{k}", h5o["point"][k], h5o_p)
    key(f"H5_v1.0_{k}_ci95", h5o["ci95"][k], h5o_p)
key("H5_v1.0_n_exp", h5o["n_exp"], h5o_p)
key("H5_v1.0_decision", h5o["decision_H5"], h5o_p)
dec, dec_p = J(RUN, "08_summary", "decisions.json")
key("holm_p", dec["holm_p"], dec_p)
key("raw_p", dec["raw_p"], dec_p)
key("final_decisions", dec["final_decisions"], dec_p)

t2 = [
    {"hypothesis": "H1 (primary)", "estimand": "p_eff,L (through-origin slope of y on u)", "population": "P_L",
     "n_entries": h1["n"], "n_formulas": h1["n_formulas"], "estimate": h1["p_hat"], "ci95_lo": h1["ci_lo"],
     "ci95_hi": h1["ci_hi"], "p_raw": "", "p_holm": "", "criterion": "95%% CI inside calibrated L2 band [%.3f, %.3f]" %
     tuple(cal["bands"]["L2"]), "decision": h1["decision"], "source": rel(h1_p)},
    {"hypothesis": "H2", "estimand": "delta = beta_W - beta_B", "population": "P_all", "n_entries": h24["n_P_all"],
     "n_formulas": h24["n_formulas_P_all"], "estimate": h24["point"]["delta"], "ci95_lo": h24["ci95"]["delta"][0],
     "ci95_hi": h24["ci95"]["delta"][1], "p_raw": h24["p_H2_two_sided"], "p_holm": dec["holm_p"]["H2"],
     "criterion": "CI excludes 0 and |delta|>=0.15", "decision": dec["final_decisions"]["H2"], "source": rel(h24_p)},
    {"hypothesis": "H3", "estimand": "Spearman rho(r, b)", "population": "P_all, Delta>=0.3 eV", "n_entries": h24["n_H3"],
     "n_formulas": h24["n_formulas_H3"], "estimate": h24["point"]["rho_r_b"], "ci95_lo": h24["ci95"]["rho_r_b"][0],
     "ci95_hi": h24["ci95"]["rho_r_b"][1], "p_raw": h24["p_H3_one_sided_less"], "p_holm": dec["holm_p"]["H3"],
     "criterion": "rho<=-0.2 and CI upper<0 (reject if CI lower>-0.1)", "decision": dec["final_decisions"]["H3"],
     "source": rel(h24_p)},
    {"hypothesis": "H4", "estimand": "p_L - p_F,A ; p_F,B - p_L", "population": "P_L vs P_F",
     "n_entries": f"{h24['n_P_L']} / {h24['n_P_F']}", "n_formulas": f"{pc['P_L']['n_formulas']} / {h24['n_formulas_P_F']}",
     "estimate": f"{h24['point']['d_L_minus_FA']} ; {h24['point']['d_FB_minus_L']}",
     "ci95_lo": f"{h24['ci95']['d_L_minus_FA'][0]} ; {h24['ci95']['d_FB_minus_L'][0]}",
     "ci95_hi": f"{h24['ci95']['d_L_minus_FA'][1]} ; {h24['ci95']['d_FB_minus_L'][1]}",
     "p_raw": h24["p_H4_IUT"], "p_holm": dec["holm_p"]["H4"], "criterion": "both differences' CIs > 0",
     "decision": dec["final_decisions"]["H4"], "source": rel(h24_p)},
    {"hypothesis": "H5 (validation, v1.1 primary)", "estimand": "p_eff,all - p_exp (E_ref = MBJ gap)",
     "population": "P_exp", "n_entries": h5["n_exp"], "n_formulas": h5["n_formulas_exp"],
     "estimate": h5["point"]["diff_V2"], "ci95_lo": h5["ci95"]["diff_V2"][0], "ci95_hi": h5["ci95"]["diff_V2"][1],
     "p_raw": h5["p_H5_one_sided"], "p_holm": dec["holm_p"]["H5"],
     "criterion": "diff CI > 0 and p_exp CI overlaps/below L1 [%.3f, %.3f]" % tuple(cal["bands"]["L1"]),
     "decision": dec["final_decisions"]["H5"], "source": rel(h5_p)},
]
pd.DataFrame(t2).to_csv(os.path.join(T, "table2_hypothesis_tests.csv"), index=False)
pest = [
    ("p_eff,L (P_L)", h1["p_hat"], h1["ci_lo"], h1["ci_hi"], h1["n"], rel(h1_p)),
    ("p_eff,all (P_all)", h5["point"]["p_all"], *h5["ci95"]["p_all"], h24["n_P_all"], rel(h5_p)),
    ("p_F,A (P_F, convention A)", h24["point"]["p_FA"], *h24["ci95"]["p_FA"], h24["n_P_F"], rel(h24_p)),
    ("p_F,B (P_F, convention B)", h24["point"]["p_FB"], *h24["ci95"]["p_FB"], h24["n_P_F"], rel(h24_p)),
    ("beta_W (within)", h24["point"]["beta_W"], *h24["ci95"]["beta_W"], h24["n_P_all"], rel(h24_p)),
    ("beta_B (between, MBJ level)", h24["point"]["beta_B"], *h24["ci95"]["beta_B"], h24["n_P_all"], rel(h24_p)),
    ("Penn decomposition 2 b(ln hbar w_p | X)", h24["point"]["penn_2b_lnwp"], *h24["ci95"]["penn_2b_lnwp"], h24["n_P_all"], rel(h24_p)),
    ("Penn decomposition -2 b(ln E_P,M | X)", h24["point"]["penn_minus2b_lnEP"], *h24["ci95"]["penn_minus2b_lnEP"], h24["n_P_all"], rel(h24_p)),
    ("rho(r, ln hbar w_p)", h24["point"]["rho_r_lnwp"], *h24["ci95"]["rho_r_lnwp"], h24["n_H3"], rel(h24_p)),
    ("p_exp V2 (E_ref = MBJ gap)", h5["point"]["p_exp_V2"], *h5["ci95"]["p_exp_V2"], h5["n_exp"], rel(h5_p)),
    ("p_exp V1 (E_ref = Matbench gap)", h5["point"]["p_exp_V1"], *h5["ci95"]["p_exp_V1"], h5["n_V1"], rel(h5_p)),
    ("p_eff(MBJ) on P_exp entries [exploratory A-13]", h5["point"]["p_eff_MBJ_on_Pexp"], *h5["ci95"]["p_eff_MBJ_on_Pexp"], h5["n_exp"], rel(h5_p)),
    ("p_L / p_exp V2 ratio", h5["point"]["ratio_pL_over_pexpV2"], *h5["ci95"]["ratio_pL_over_pexpV2"], h5["n_exp"], rel(h5_p)),
    ("S13 with-intercept slope (P_L)", h1["with_intercept_slope"], "", "", h1["n"], rel(h1_p)),
    ("S13 with-intercept intercept (P_L)", h1["with_intercept_a"], "", "", h1["n"], rel(h1_p)),
]
pd.DataFrame(pest, columns=["quantity", "estimate", "ci95_lo", "ci95_hi", "n", "source"]).to_csv(
    os.path.join(T, "secondary_estimates.csv"), index=False)

# ---------------------------------------------------------------- sensitivity, heterogeneity, experimental
sens_p = os.path.join(RUN, "07_nc1_sensitivity", "sensitivity.csv")
sens = pd.read_csv(sens_p)
sens.to_csv(os.path.join(T, "sensitivity_S1_S13.csv"), index=False)
for _, r in sens.iterrows():
    key(f"sens_{r['analysis']}", {"n": int(r["n"]), "p_hat": r["p_hat"], "ci": [r["ci_lo"], r["ci_hi"]],
                                  **({"intercept": r["intercept"], "intercept_ci": [r["intercept_ci_lo"], r["intercept_ci_hi"]]}
                                     if pd.notna(r.get("intercept")) else {}),
                                  **({"gamma": r["gamma"], "gamma_ci": [r["gamma_ci_lo"], r["gamma_ci_hi"]]}
                                     if pd.notna(r.get("gamma")) else {})}, sens_p)
het_p = os.path.join(RUN, "07_nc1_sensitivity", "heterogeneity_S12.csv")
het = pd.read_csv(het_p)
het.to_csv(os.path.join(T, "heterogeneity_S12.csv"), index=False)
tr, tr_p = J(RUN, "07_nc1_sensitivity", "heterogeneity_trend.json")
key("S12_trend_Q5_minus_Q1", tr, tr_p)
for _, r in het.iterrows():
    key(f"het_{r['analysis']}", {"n": int(r["n"]), "p_hat": r["p_hat"], "ci": [r["ci_lo"], r["ci_hi"]]}, het_p)
em.to_csv(os.path.join(T, "experimental_matches.csv"), index=False)
pd.read_csv(os.path.join(RUN10, "06_experimental_h5", "experimental_matches.csv")).to_csv(
    os.path.join(T, "experimental_matches_v1_0_literal.csv"), index=False)
bl_p = os.path.join(RUN, "06_experimental_h5", "baselines_mdare.csv")
bl = pd.read_csv(bl_p)
bl.to_csv(os.path.join(T, "baselines_mdare.csv"), index=False)
for _, r in bl.iterrows():
    key(f"MdARE_{r['baseline']}", {"pct": r["MdARE_pct"], "ci": [r["ci_lo"], r["ci_hi"]],
                                   "diff_vs_B2_pp": r["diff_vs_B2_pp"], "diff_ci": [r["diff_ci_lo"], r["diff_ci_hi"]]}, bl_p)
ex_p = os.path.join(EXP, "exploratory_h5_variants.csv")
ex = pd.read_csv(ex_p)
ex.to_csv(os.path.join(T, "exploratory_h5_variants.csv"), index=False)
shutil.copy(os.path.join(EXP, "polymorph_overrides.csv"), os.path.join(T, "exploratory_polymorph_overrides.csv"))
for _, r in ex.iterrows():
    key(f"explH5_{r['variant']}", {k: (v.item() if hasattr(v, "item") else v) for k, v in r.items() if k != "variant"}, ex_p)
pd.DataFrame([
    {"version": "v1.0 literal", "run": PR["v1_0_literal_run"], "n_exp": h5o["n_exp"], "p_exp_V2": h5o["point"]["p_exp_V2"],
     "ci_lo": h5o["ci95"]["p_exp_V2"][0], "ci_hi": h5o["ci95"]["p_exp_V2"][1], "diff_V2": h5o["point"]["diff_V2"],
     "diff_ci_lo": h5o["ci95"]["diff_V2"][0], "diff_ci_hi": h5o["ci95"]["diff_V2"][1], "decision": h5o["decision_H5"]},
    {"version": "v1.1 (A-18..A-20), primary", "run": PR["primary_run"], "n_exp": h5["n_exp"], "p_exp_V2": h5["point"]["p_exp_V2"],
     "ci_lo": h5["ci95"]["p_exp_V2"][0], "ci_hi": h5["ci95"]["p_exp_V2"][1], "diff_V2": h5["point"]["diff_V2"],
     "diff_ci_lo": h5["ci95"]["diff_V2"][0], "diff_ci_hi": h5["ci95"]["diff_V2"][1], "decision": h5["decision_H5"]},
]).to_csv(os.path.join(T, "h5_v1_0_vs_v1_1.csv"), index=False)
shutil.copy(pdiag_p, os.path.join(T, "pc1_diagnostic_SYNTHETIC.csv"))
for _, r in pdiag.iterrows():
    key(f"PC1diag_vc{r['valence_error_sd']}_p{int(r['p_true'])}", {"bias": r["bias"], "coverage": r["coverage"]}, pdiag_p)
ic = pd.read_csv(os.path.join(T, "independent_check.csv"))
key("independent_check_all_agree", bool(ic.loc[ic["agree"] != "n/a", "agree"].astype(str).eq("True").all()),
    os.path.join(T, "independent_check.csv"))
key("independent_check_wdd_pages", int(float(ic.loc[ic.quantity == "wdd_pages_rechecked", "independent"].iloc[0])),
    os.path.join(T, "independent_check.csv"))
env, env_p = J(RUN, "00_checksums", "checksums_and_env.json")
key("environment", env["environment"], env_p)

# ---------------------------------------------------------------- figure source data
L = tab[pops["P_L"]]
A = tab[pops["P_all"]]
# Fig 1: distributions + flow
flow = pd.read_csv(flow_p)
f1 = [{"panel": "a", "series": "flow", "label": r["step"], "value": r["n_remaining"]} for _, r in flow.iterrows()]
for nm, d in (("P_all", A), ("P_L", L)):
    for c in ("Eg_O", "Delta", "eps_O"):
        f1 += [{"panel": {"Eg_O": "b", "Delta": "c", "eps_O": "d"}[c], "series": nm, "label": c, "value": v} for v in d[c].values]
pd.DataFrame(f1).to_csv(os.path.join(F, "fig1_dataset.csv"), index=False)
# Fig 2: H1
f2 = L[["jid", "formula", "u", "y", "EgO_over_EP"]].assign(panel="a", series="P_L entry")
f2b = het[het["group_type"] == "EgO/E_P quintile"][["population", "group", "EgO_over_EP_median", "p_hat", "ci_lo", "ci_hi", "n"]]
f2b = f2b.rename(columns={"population": "series", "group": "quintile"}).assign(panel="b")
p2syn = pd.read_csv(os.path.join(RUN, "02_controls_calibration", "pc2_spectra_SYNTHETIC.csv.gz"))
f2c = p2syn[["c", "limit", "Delta"]].assign(panel="c", series="SYNTHETIC PC2")
params = pd.DataFrame([{"panel": "params", "series": k, "p_hat": v} for k, v in {
    "p_hat": h1["p_hat"], "ci_lo": h1["ci_lo"], "ci_hi": h1["ci_hi"], "int_a": h1["with_intercept_a"],
    "int_slope": h1["with_intercept_slope"], "c10": cal["c10"], "c90": cal["c90"],
    "L1_lo": cal["bands"]["L1"][0], "L1_hi": cal["bands"]["L1"][1], "L2_lo": cal["bands"]["L2"][0],
    "L2_hi": cal["bands"]["L2"][1], "L3_lo": cal["bands"]["L3"][0], "L3_hi": cal["bands"]["L3"][1]}.items()])
pd.concat([f2, f2b, f2c, params], ignore_index=True).to_csv(os.path.join(F, "fig2_h1.csv"), index=False)
# Fig 3: forest
pick = ["main_P_L", "main_P_all", "S1_per_component_P_L", "S2_drop_intercalated_P_L", "S3_add_2Dbulk_P_L",
        "S4_ICSD_P_L", "S5_one_per_formula_P_L", "S6_Delta_ge_0.5_P_L", "S6_EgO_ge_1.0_P_L", "S7_DFPT_subset_IPA_P_L",
        "S7_EP_from_DFPT_P_L", "S7_covariate_lnDFPT_over_IPA_P_L", "S8_TheilSen_P_L", "S8_Huber_P_L", "S9_drop_K_Ca_P_L",
        "S10_eps_le_20_P_L", "S13_with_intercept_P_L", "V_H1_without_Pexp_jids_P_L", "desc_P_F_convA", "desc_P_F_convB",
        "desc_P_TM"]
fam = [a for a in sens["analysis"] if a.startswith("desc_family_")]
f3 = sens[sens["analysis"].isin(pick + fam)][["analysis", "population", "n", "p_hat", "ci_lo", "ci_hi"]].copy()
# primary row uses the H1 file (same estimator; the sensitivity rerun used a different bootstrap stream)
f3.loc[f3["analysis"] == "main_P_L", ["ci_lo", "ci_hi"]] = [h1["ci_lo"], h1["ci_hi"]]
f3.loc[f3["analysis"] == "main_P_all", ["ci_lo", "ci_hi"]] = h5["ci95"]["p_all"]
f3["order"] = f3["analysis"].map({a: i for i, a in enumerate(pick + fam)})
f3 = f3.sort_values("order")
f3["band_L1_lo"], f3["band_L1_hi"] = cal["bands"]["L1"]
f3["band_L2_lo"], f3["band_L2_hi"] = cal["bands"]["L2"]
f3["band_L3_lo"], f3["band_L3_hi"] = cal["bands"]["L3"]
f3.to_csv(os.path.join(F, "fig3_forest.csv"), index=False)
# Fig 4: H2
rng = np.random.default_rng(20261130)
arrows = A.iloc[rng.choice(len(A), 300, replace=False)]
f4a = A[["jid", "X_M", "Y_M"]].assign(panel="a", series="P_all MBJ level")
f4ar = arrows[["jid", "X_O", "Y_O", "X_M", "Y_M"]].assign(panel="a", series="arrow O->M (300 random)")
f4b = pd.DataFrame([{"panel": "b", "series": k, "est": h24["point"][k], "lo": h24["ci95"][k][0], "hi": h24["ci95"][k][1]}
                    for k in ("beta_W", "beta_B", "delta", "penn_2b_lnwp", "penn_minus2b_lnEP")] +
                   [{"panel": "params", "series": "alpha_B", "est": h24["point"]["alpha_B"]}])
pd.concat([f4a, f4ar, f4b], ignore_index=True).to_csv(os.path.join(F, "fig4_h2.csv"), index=False)
# Fig 5: H3
h3 = pd.read_csv(os.path.join(RUN, "05_h2_h3_h4", "h3_points.csv"))
f5 = h3[["jid", "r", "b", "hbar_wp_A"]].assign(panel="a")
f5b = pd.DataFrame([{"panel": "b", "series": k, "est": h24["point"][k], "lo": h24["ci95"][k][0], "hi": h24["ci95"][k][1]}
                    for k in ("rho_r_b", "rho_r_lnwp")])
pd.concat([f5, f5b], ignore_index=True).to_csv(os.path.join(F, "fig5_h3.csv"), index=False)
# Fig 6: H5
preds = pd.read_csv(os.path.join(RUN, "06_experimental_h5", "baseline_predictions.csv"))
f6a = preds.assign(panel="a")
f6b = bl.assign(panel="b")
f6c = pd.DataFrame([{"panel": "c", "series": s, "est": e, "lo": lo, "hi": hi, "n": n} for s, e, lo, hi, n in [
    ("p_eff,L (MBJ, P_L)", h1["p_hat"], h1["ci_lo"], h1["ci_hi"], h1["n"]),
    ("p_eff,all (MBJ, P_all)", h5["point"]["p_all"], *h5["ci95"]["p_all"], h24["n_P_all"]),
    ("p_eff (MBJ) on matched entries", h5["point"]["p_eff_MBJ_on_Pexp"], *h5["ci95"]["p_eff_MBJ_on_Pexp"], h5["n_exp"]),
    ("p_exp (E_ref = MBJ gap)", h5["point"]["p_exp_V2"], *h5["ci95"]["p_exp_V2"], h5["n_exp"]),
    ("p_exp (E_ref = expt. gap)", h5["point"]["p_exp_V1"], *h5["ci95"]["p_exp_V1"], h5["n_V1"])]] +
    [{"panel": "bands", "series": k, "lo": v[0], "hi": v[1]} for k, v in cal["bands"].items()])
pd.concat([f6a, f6b, f6c], ignore_index=True).to_csv(os.path.join(F, "fig6_h5.csv"), index=False)
# Supplementary S1: controls
s1 = []
for nm in ("P_L", "P_all"):
    d = pd.read_csv(os.path.join(RUN, "07_nc1_sensitivity", f"nc1_permutations_{nm}.csv.gz"))
    s1 += [{"panel": "a", "series": nm, "value": v} for v in d["perm_R2"].values]
    s1.append({"panel": "a_real", "series": nm, "value": float(nc1.loc[nc1.population == nm, "real_R2"].iloc[0])})
plc = tab[pops["P_placebo"]]
s1 += [{"panel": "b", "series": "P_placebo y", "value": v} for v in plc["y"].values]
s1 += [{"panel": "b_ref", "series": "P_L y", "value": v} for v in L["y"].values]
p1r = pd.read_csv(os.path.join(RUN, "02_controls_calibration", "pc1_replicates_SYNTHETIC.csv.gz"))
s1 += [{"panel": "c", "series": f"p={int(r.p_true)}", "value": r["p_hat"] - r["p_true"], "covered": r["covered"]}
       for _, r in p1r.iterrows()]
s1 += [{"panel": "d", "series": f"sd={r['valence_error_sd']}", "label": f"p={int(r['p_true'])}", "value": r["coverage"],
        "bias": r["bias"]} for _, r in pdiag.iterrows()]
pd.DataFrame(s1).to_csv(os.path.join(F, "figS1_controls.csv"), index=False)
# Supplementary S2: H1 diagnostics
h1pts = pd.read_csv(os.path.join(RUN, "04_h1", "h1_points.csv"))
h1pts[["jid", "u", "y", "resid", "EgO_over_EP", "Delta", "family"]].to_csv(os.path.join(F, "figS2_h1_diagnostics.csv"), index=False)
# Supplementary S3: experimental variants
ex[["variant", "n_materials", "p_exp_V2", "p_exp_V2_lo", "p_exp_V2_hi", "p_eff_MBJ_on_Pexp", "p_eff_MBJ_lo",
    "p_eff_MBJ_hi", "diff_V2", "diff_lo", "diff_hi"]].assign(
    v10_n=h5o["n_exp"], v10_p_exp=h5o["point"]["p_exp_V2"], v10_lo=h5o["ci95"]["p_exp_V2"][0],
    v10_hi=h5o["ci95"]["p_exp_V2"][1], v10_mbj=h5o["point"]["p_eff_MBJ_on_Pexp"],
    v10_mbj_lo=h5o["ci95"]["p_eff_MBJ_on_Pexp"][0], v10_mbj_hi=h5o["ci95"]["p_eff_MBJ_on_Pexp"][1], L1_lo=cal["bands"]["L1"][0], L1_hi=cal["bands"]["L1"][1],
    L2_lo=cal["bands"]["L2"][0], L2_hi=cal["bands"]["L2"][1]).to_csv(os.path.join(F, "figS3_h5_variants.csv"), index=False)
# Supplementary S4: heterogeneity by family / crystal system
het[het["group_type"].isin(["family", "crystal_system"])][["group_type", "group", "n", "p_hat", "ci_lo", "ci_hi"]].assign(
    L2_lo=cal["bands"]["L2"][0], L2_hi=cal["bands"]["L2"][1]).to_csv(os.path.join(F, "figS4_heterogeneity.csv"), index=False)

# post-hoc exploratory X1-X3 (A-24)
EX2 = os.path.join(ROOT, PR["exploratory_h2_h5"])
for fn in ("x1_delta_variants.csv", "x3_offset_model_by_family_P_L.csv"):
    shutil.copy(os.path.join(EX2, fn), os.path.join(T, "exploratory_" + fn))
x1 = pd.read_csv(os.path.join(EX2, "x1_delta_variants.csv"))
for _, r in x1.iterrows():
    key(f"explX1_delta_{r['variant']}", {"n": int(r["n"]), "beta_W": r["beta_W"], "beta_B": r["beta_B"],
                                          "delta": r["delta"], "delta_ci": [r["delta_lo"], r["delta_hi"]],
                                          "beta_B_ci": [r["beta_B_lo"], r["beta_B_hi"]]}, os.path.join(EX2, "x1_delta_variants.csv"))
x2, x2_p = J(EX2, "x2_like_for_like.json")
key("explX2_like_for_like_MBJ_minus_exp", x2, x2_p)
x3 = pd.read_csv(os.path.join(EX2, "x3_offset_model_by_family_P_L.csv"))
for _, r in x3.iterrows():
    key(f"explX3_offset_{r['group']}", {"n": int(r["n"]), "intercept": r["intercept"], "intercept_ci": [r["intercept_lo"], r["intercept_hi"]],
                                         "slope": r["slope"], "slope_ci": [r["slope_lo"], r["slope_hi"]]}, os.path.join(EX2, "x3_offset_model_by_family_P_L.csv"))
json.dump(KEY, open(os.path.join(ROOT, "results", "key_numbers.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(f"{len(KEY)} key numbers written; tables in {rel(T)}; figure sources in {rel(F)}")
