"""POST-HOC EXPLORATORY extensions (AMENDMENTS A-24). Not confirmatory.

X1  delta = beta_W - beta_B under the S-variants of the SAP (P_L, S2 3D-bulk only, S4 ICSD, S5 one per formula,
    S10 eps<=20, Delta>=0.3 eV) and with the between fit at the OPT level instead of the MBJ level.
X2  like-for-like difference p_eff(MBJ on matched crystals) - p_exp from the stored joint H5 bootstrap draws.
X3  offset model: y = a + p u in P_L by anion family (descriptive).
Usage: .venv/bin/python -I scripts/exploratory_h2_h5.py results/raw/run_<UTC>
"""
import datetime as dt
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp.constants import N_BOOT  # noqa: E402
from pennresp.stats import ClusterIndex, ols_intercept, pct_ci, rng_for  # noqa: E402

RUN = os.path.abspath(sys.argv[1])
ts = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
OUT = os.path.join(ROOT, "results", "raw", f"exploratory_h2_h5_{ts}")
os.makedirs(OUT)
t = pd.read_csv(os.path.join(RUN, "01_build", "analysis_table.csv.gz"))
A = t[t["pop__P_all"].astype(bool)]
L = t[t["pop__P_L"].astype(bool)]


def delta_stats(d, level="M"):
    dY, dX = -d["y"].values, d["dX"].values
    bw = float(np.sum(dY * dX) / np.sum(dX * dX))
    X, Y = (d["X_M"].values, d["Y_M"].values) if level == "M" else (d["X_O"].values, d["Y_O"].values)
    _, bb, _ = ols_intercept(X, Y)
    return bw, bb, bw - bb


rows = []
variants = {"P_all (primary H2)": (A, "M"), "P_all, between at OPT level": (A, "O"), "P_L": (L, "M"),
            "S2 3D-bulk label only": (A[A["dim_class"] == "3D-bulk"], "M"), "S4 ICSD-tagged": (A[A["icsd"].astype(bool)], "M"),
            "S5 one per formula": (A.sort_values("E_form").groupby("formula", as_index=False).head(1), "M"),
            "S10 eps <= 20": (A[(A["eps_O"] <= 20) & (A["eps_M"] <= 20)], "M"),
            "Delta >= 0.3 eV": (A[A["Delta"] >= 0.3], "M")}
for name, (d, lev) in variants.items():
    bw, bb, dl = delta_stats(d, lev)
    ci = ClusterIndex(d["formula"].values)
    rng = rng_for("X1_" + name)
    bs = np.array([delta_stats(d.iloc[ci.draw(rng)], lev) for _ in range(N_BOOT)])
    rows.append({"variant": name, "label": "POST-HOC EXPLORATORY" if name != "P_all (primary H2)" else "primary rerun",
                 "n": len(d), "n_formulas": d["formula"].nunique(), "beta_W": bw, "beta_W_lo": pct_ci(bs[:, 0])[0],
                 "beta_W_hi": pct_ci(bs[:, 0])[1], "beta_B": bb, "beta_B_lo": pct_ci(bs[:, 1])[0],
                 "beta_B_hi": pct_ci(bs[:, 1])[1], "delta": dl, "delta_lo": pct_ci(bs[:, 2])[0],
                 "delta_hi": pct_ci(bs[:, 2])[1]})
    print(rows[-1])
x1 = pd.DataFrame(rows)
x1.to_csv(os.path.join(OUT, "x1_delta_variants.csv"), index=False)

bd = pd.read_csv(os.path.join(RUN, "06_experimental_h5", "h5_bootstrap_draws.csv.gz"))
h5 = json.load(open(os.path.join(RUN, "06_experimental_h5", "h5.json")))
diff = bd["p_eff_MBJ_on_Pexp"] - bd["p_exp_V2"]
x2 = {"label": "POST-HOC EXPLORATORY", "estimate": h5["point"]["p_eff_MBJ_on_Pexp"] - h5["point"]["p_exp_V2"],
      "ci95": pct_ci(diff), "share_draws_le_0": float((diff <= 0).mean()), "n": h5["n_exp"],
      "source": "06_experimental_h5/h5_bootstrap_draws.csv.gz (same 4,000 joint draws as H5)"}
json.dump(x2, open(os.path.join(OUT, "x2_like_for_like.json"), "w"), indent=1, default=float)
print(x2)

rows = []
for fam, d in [("all P_L", L)] + list(L.groupby("family")):
    if len(d) < 15:
        continue
    a, b, _ = ols_intercept(d["u"].values, d["y"].values)
    ci = ClusterIndex(d["formula"].values)
    rng = rng_for("X3_" + fam)
    bs = np.array([ols_intercept(d["u"].values[i], d["y"].values[i])[:2] for i in (ci.draw(rng) for _ in range(N_BOOT))])
    rows.append({"group": fam, "label": "POST-HOC EXPLORATORY", "n": len(d), "intercept": a,
                 "intercept_lo": pct_ci(bs[:, 0])[0], "intercept_hi": pct_ci(bs[:, 0])[1], "slope": b,
                 "slope_lo": pct_ci(bs[:, 1])[0], "slope_hi": pct_ci(bs[:, 1])[1]})
x3 = pd.DataFrame(rows)
x3.to_csv(os.path.join(OUT, "x3_offset_model_by_family_P_L.csv"), index=False)
print(x3.to_string(index=False))
print("output:", OUT)
