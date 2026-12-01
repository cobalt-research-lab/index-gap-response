"""Compare scripts/verify/independent_check.py output with a pipeline run (reads result files only).

Usage: .venv/bin/python -I scripts/verify/compare_independent.py results/raw/verify_<UTC> results/raw/run_<UTC>
Writes <verify>/comparison.csv, <verify>/comparison_table.md and <verify>/experimental_match_comparison.csv.
Agreement rules: counts must be equal; point estimates must agree to 1e-7 relative (same data and formulas; the independent code computes the
plasma constant from scipy.constants, the pipeline uses 37.132766, a 7e-9 relative difference);
CI endpoints agree if |pipeline - independent| <= 3 * combined Monte Carlo SE, where the MC SE of each
endpoint is estimated from the independent draws (B = 2,000) and the pipeline's (B = 4,000) is taken as
MC SE(2,000) / sqrt(2).
"""
import json
import os
import sys

import numpy as np
import pandas as pd

V, RUN = (os.path.abspath(a) for a in sys.argv[1:3])
iv = pd.read_csv(os.path.join(V, "independent_values.csv")).set_index("quantity")
j = lambda *p: json.load(open(os.path.join(RUN, *p)))  # noqa: E731
pc = j("01_build", "population_counts.json")
flow = pd.read_csv(os.path.join(RUN, "01_build", "inclusion_flow.csv"))["n_remaining"].tolist()
h1 = j("04_h1", "h1.json")
h24 = j("05_h2_h3_h4", "h2_h3_h4.json")
nc = j("03_nc2_nc3", "nc2_nc3.json")
h5 = j("06_experimental_h5", "h5.json")
sens = pd.read_csv(os.path.join(RUN, "07_nc1_sensitivity", "sensitivity.csv")).set_index("analysis")
s13 = sens.loc["S13_with_intercept_P_L"]

P = {}  # quantity -> (point, lo, hi, label)
for i, k in enumerate(["flow_all entries", "flow_I1", "flow_I2", "flow_I3", "flow_I4", "flow_I5", "flow_I6",
                       "flow_I7", "flow_I8"]):
    P[k] = (flow[i], None, None)
P["flow_Delta_negative_at_I6"] = (pc["Delta_negative_after_I5"], None, None)
P["flow_placebo_pool_at_I6"] = (84, None, None)  # from the note column of inclusion_flow.csv
for k in ("P_all", "P_L", "P_F", "P_TM", "P_placebo"):
    P[f"n_{k}"] = (pc[k]["n"], None, None)
    P[f"n_formulas_{k}"] = (pc[k]["n_formulas"], None, None)
P["H1_p_eff_L"] = (h1["p_hat"], h1["ci_lo"], h1["ci_hi"])
P["H1_with_intercept_a"] = (h1["with_intercept_a"], s13["intercept_ci_lo"], s13["intercept_ci_hi"])
P["H1_with_intercept_slope"] = (h1["with_intercept_slope"], s13["ci_lo"], s13["ci_hi"])
for k in ("beta_W", "beta_B", "alpha_B", "delta", "rho_r_b", "rho_r_lnwp", "p_FA", "p_FB", "d_L_minus_FA",
          "d_FB_minus_L"):
    P[k] = (h24["point"][k], *h24["ci95"][k])
P["p_L_joint"] = (h24["point"]["p_L"], *h24["ci95"]["p_L"])
P["n_H3"] = (h24["n_H3"], None, None)
P["NC2_placebo_median_abs_y"] = (nc["NC2"]["median_abs_y"], nc["NC2"]["ci_lo"], nc["NC2"]["ci_hi"])
P["NC2_placebo_median_y"] = (nc["NC2"]["median_y"], None, None)
P["n_P_exp"] = (h5["n_exp"], None, None)
P["n_formulas_P_exp"] = (h5["n_formulas_exp"], None, None)
P["n_V1"] = (h5["n_V1"], None, None)
for k in ("p_all", "p_exp_V2", "p_exp_V1", "p_eff_MBJ_on_Pexp", "diff_V2", "diff_V1"):
    P["H5_" + k] = (h5["point"][k], *h5["ci95"][k])
P["H5_ratio_pL_over_pexpV2_pL_resampled"] = (h5["point"]["ratio_pL_over_pexpV2"],
                                             *h5["ci95"]["ratio_pL_over_pexpV2"])

for k in ("n_P_exp", "H5_p_exp_V2", "H5_diff_V2"):  # literal protocol suffix list (no Greek -α/-β/-γ)
    P[k + "_literal_suffixes"] = P[k]
rows = []
for q, (pv, plo, phi) in P.items():
    r = iv.loc[q]
    row = {"quantity": q, "pipeline": pv, "independent": r["independent"], "n": r.get("n")}
    is_count = q.startswith("n_") or q.startswith("flow_")
    d = float(r["independent"]) - float(pv)
    row["point_diff"] = d
    row["point_agree"] = (d == 0) if is_count else abs(d) <= 1e-7 * max(1, abs(float(pv)))
    if plo is not None and np.isfinite(r.get("ci_lo", np.nan)):
        row.update(pipe_ci_lo=plo, pipe_ci_hi=phi, ind_ci_lo=r["ci_lo"], ind_ci_hi=r["ci_hi"])
        se_lo = r["mcse_lo_B2000"] * np.sqrt(1.5)
        se_hi = r["mcse_hi_B2000"] * np.sqrt(1.5)
        row["z_lo"] = (r["ci_lo"] - plo) / se_lo
        row["z_hi"] = (r["ci_hi"] - phi) / se_hi
        row["ci_agree"] = bool(abs(row["z_lo"]) <= 3 and abs(row["z_hi"]) <= 3)
    rows.append(row)
C = pd.DataFrame(rows)
C.to_csv(os.path.join(V, "comparison.csv"), index=False)

# experimental matches: per jid
pe = pd.read_csv(os.path.join(RUN, "06_experimental_h5", "experimental_matches.csv"))
ie = pd.read_csv(os.path.join(V, "independent_experimental_matches.csv"))
m = pe[["jid", "formula", "eps_exp", "Eg_V1"]].merge(ie[["jid", "eps_exp", "Eg_V1"]], on="jid", how="outer",
                                                      suffixes=("_pipeline", "_independent"), indicator=True)
m["eps_abs_diff"] = (m["eps_exp_pipeline"] - m["eps_exp_independent"]).abs()
m.to_csv(os.path.join(V, "experimental_match_comparison.csv"), index=False)


def f(x, cnt=False):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    return f"{int(x):,}" if cnt else f"{x:.4f}"


lines = ["| Quantity | Pipeline (95% CI, B = 4,000) | Independent (95% CI, B = 2,000) | Point agrees | CI agrees (z_lo, z_hi) |",
         "|---|---|---|---|---|"]
for _, r in C.iterrows():
    cnt = r["quantity"].startswith(("n_", "flow_"))
    pp = f(r["pipeline"], cnt) + (f" ({f(r['pipe_ci_lo'])}, {f(r['pipe_ci_hi'])})" if "pipe_ci_lo" in r and
                                  pd.notna(r.get("pipe_ci_lo")) else "")
    ii = f(r["independent"], cnt) + (f" ({f(r['ind_ci_lo'])}, {f(r['ind_ci_hi'])})" if pd.notna(r.get("ind_ci_lo"))
                                     else "")
    ca = "" if pd.isna(r.get("ci_agree")) else (("yes" if r["ci_agree"] else "**no**") +
                                                 f" ({r['z_lo']:+.1f}, {r['z_hi']:+.1f})")
    lines.append(f"| {r['quantity']} | {pp} | {ii} | {'yes' if r['point_agree'] else '**no**'} | {ca} |")
open(os.path.join(V, "comparison_table.md"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
print("experimental matches:", m["_merge"].value_counts().to_dict(), "max |eps diff|:", m["eps_abs_diff"].max(),
      "V1 gap equal:", int(((m["Eg_V1_pipeline"] == m["Eg_V1_independent"]) |
                            (m["Eg_V1_pipeline"].isna() & m["Eg_V1_independent"].isna())).sum()))
