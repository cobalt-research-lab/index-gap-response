"""Pilot / methodological validation on SYNTHETIC data only (spec §19). No real outcome is touched.

1. PC1 diagnostic (post hoc, after PC1 failed coverage): same generator without the valence-count error, and with it,
   to locate the source of under-coverage.
2. End-to-end synthetic data set with known p (P_L-like p=2, P_F-like p=2 with convention-A undercount), run through
   the production analysis functions h1, h2_h3_h4, nc1, sensitivity (subset), and checks of recovery.
Outputs: results/raw/pilot_<UTC>/ (new folder each time).
"""
import datetime as dt
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp import analysis, controls, physics  # noqa: E402
from pennresp.stats import rng_for  # noqa: E402

ts = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
OUT = os.path.join(ROOT, "results", "raw", f"pilot_{ts}")
os.makedirs(OUT)
log = {}

# ---- 1. PC1 diagnostic
t = time.time()


def pc1_variant(p, rng, vc_sd, reps=200):
    rows = []
    for _ in range(reps):
        # replicate controls.pc1_replicate with a configurable valence-count error
        n, G = 861, 300
        eg = rng.lognormal(np.log(3.0), 0.5, n)
        bad = (eg < 0.1) | (eg > 12)
        while bad.any():
            eg[bad] = rng.lognormal(np.log(3.0), 0.5, bad.sum())
            bad = (eg < 0.1) | (eg > 12)
        wp = rng.uniform(14, 30, n)
        ep = eg * (1 + rng.gamma(2.0, 0.6, n))
        eps_o = 1 + (wp / ep) ** 2
        dl = rng.uniform(0.05, 3.0, n) * (0.3 + 0.7 * rng.beta(2, 2, n))
        eps_m = physics.apply_penn_law(eps_o, dl, ep, p)
        cl = rng.choice(G, n, p=rng.dirichlet(np.ones(G)))
        eo = 1 + (eps_o - 1) * np.exp(rng.normal(0, 0.02, n))
        em = 1 + (eps_m - 1) * np.exp(rng.normal(0, 0.02, n))
        vc = np.exp(rng.normal(0, vc_sd, G))[cl]
        u = physics.response_u(dl, physics.penn_gap(wp * vc, eo))
        y = physics.response_y(eo, em)
        from pennresp.stats import bootstrap_ols_origin, ols_origin, pct_ci
        b = bootstrap_ols_origin(u, y, cl, 500, rng)
        lo, hi = pct_ci(b)
        rows.append((ols_origin(u, y), lo <= p <= hi))
    a = np.array(rows, float)
    return {"p_true": p, "valence_error_sd": vc_sd, "bias": float(a[:, 0].mean() - p), "coverage": float(a[:, 1].mean())}


diag = []
for vc in (0.0, 0.05, 0.10):
    for p in (1, 2, 3):
        diag.append(pc1_variant(p, rng_for(f"pilot_pc1_vc{vc}_p{p}"), vc))
diag = pd.DataFrame(diag)
diag.insert(0, "label", "SYNTHETIC")
diag.to_csv(os.path.join(OUT, "pc1_diagnostic_SYNTHETIC.csv"), index=False)
log["pc1_diagnostic_runtime_s"] = time.time() - t
print(diag.to_string(index=False))

# ---- 2. end-to-end synthetic table through production code
rng = rng_for("pilot_end_to_end")
N = 3000
G = 2000
form = np.array([f"F{i}" for i in rng.choice(G, N)])
eg = np.clip(rng.lognormal(np.log(2.5), 0.6, N), 0.12, 11)
wp_true = rng.uniform(12, 30, N)
ep = eg * (1 + rng.gamma(2.0, 0.6, N))
eps_o = 1 + (wp_true / ep) ** 2
dl = rng.uniform(0.05, 3.0, N) * (0.3 + 0.7 * rng.beta(2, 2, N))
p_true = 2.0
eps_m = physics.apply_penn_law(eps_o, dl, ep, p_true)
eps_o_n = 1 + (eps_o - 1) * np.exp(rng.normal(0, 0.02, N))
eps_m_n = 1 + (eps_m - 1) * np.exp(rng.normal(0, 0.02, N))
is_L = rng.random(N) < 0.3
is_F = (~is_L) & (rng.random(N) < 0.6)
# filled-d: convention A undercounts (true count = 1.5 x A), convention B overcounts (= 2.5 x A)
nvA = np.where(is_F, 1 / 1.5, 1.0)
nvB = np.where(is_F, 2.5 / 1.5, 1.0)
wpA = wp_true * np.sqrt(nvA)
wpB = wp_true * np.sqrt(nvB)
df = pd.DataFrame({"jid": [f"S-{i}" for i in range(N)], "formula": form, "family": rng.choice(["oxide", "fluoride", "other"], N),
                   "Eg_O": eg, "Eg_M": eg + dl, "Delta": dl, "eps_O": eps_o_n, "eps_M": eps_m_n,
                   "hbar_wp_A": wpA, "hbar_wp_B": wpB})
for c in "xyz":
    df[f"eps_O_{c}"] = df["eps_O"]
    df[f"eps_M_{c}"] = df["eps_M"]
df["E_P"] = physics.penn_gap(df["hbar_wp_A"], df["eps_O"])
df["E_P_B"] = physics.penn_gap(df["hbar_wp_B"], df["eps_O"])
df["E_P_M"] = physics.penn_gap(df["hbar_wp_A"], df["eps_M"])
df["u"] = physics.response_u(df["Delta"], df["E_P"])
df["u_B"] = physics.response_u(df["Delta"], df["E_P_B"])
df["y"] = physics.response_y(df["eps_O"], df["eps_M"])
df["Y_M"] = np.log(df["eps_M"] - 1)
df["X_M"] = np.log(df["Eg_M"])
df["dX"] = np.log(df["Eg_M"] / df["Eg_O"])
df["EgO_over_EP"] = df["Eg_O"] / df["E_P"]
bands = {k: tuple(v) for k, v in json.load(open(os.path.join(ROOT, "results", "calibrated_bands.json")))["bands"].items()}
r1, _, _ = analysis.h1(df[is_L], bands)
d = df.copy()
d["pop_L"], d["pop_F"] = is_L, is_F
t = time.time()
o24, _, _ = analysis.h2_h3_h4(d, B=400)
log["h2_h4_400_boot_runtime_s"] = time.time() - t
# independent numpy check of beta_W and beta_B
dY, dX = -d["y"].values, d["dX"].values
bw_np = np.linalg.lstsq(dX[:, None], dY, rcond=None)[0][0]
bb_np = np.polyfit(d["X_M"], d["Y_M"], 1)[0]
n1, _ = analysis.nc1(df[is_L], "pilot_L", B=200)
checks = {
    "H1_p_hat": r1["p_hat"], "H1_ci": [r1["ci_lo"], r1["ci_hi"]], "H1_decision_on_p2_synthetic": r1["decision"],
    "H4_p_L": o24["point"]["p_L"], "H4_p_FA": o24["point"]["p_FA"], "H4_p_FB": o24["point"]["p_FB"],
    "H4_decision": analysis.decide_h4(o24), "H4_expected": "p_FA < p_L < p_FB",
    "beta_W_code": o24["point"]["beta_W"], "beta_W_numpy": float(bw_np),
    "beta_B_code": o24["point"]["beta_B"], "beta_B_numpy": float(bb_np),
    "NC1_pilot": n1, "implied_D_expected": 1.5, "implied_D": analysis.implied_D(d[is_F], o24["point"]["p_L"]),
}
log["end_to_end"] = checks
json.dump(log, open(os.path.join(OUT, "pilot_log.json"), "w"), indent=2, default=float)
print(json.dumps(checks, indent=1, default=float))
print("pilot output:", OUT)
