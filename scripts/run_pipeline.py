"""Resumable execution of the frozen protocol v1.0 (EXPERIMENT_PROTOCOL.md §5 order of operations).

Usage (from the project root):
  .venv/bin/python -I scripts/run_pipeline.py                      # new run in results/raw/run_<UTC>
  .venv/bin/python -I scripts/run_pipeline.py --resume results/raw/run_<UTC>
  .venv/bin/python -I scripts/run_pipeline.py --resume <dir> --until 02_controls_calibration

Each step writes into <run>/<step>/ and finishes with a DONE file. Completed steps are skipped on resume. A step
directory without DONE (a failed attempt) is never overwritten: it is renamed <step>.failed_<UTC> and kept.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import traceback

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp import analysis, controls, experimental, jarvis  # noqa: E402
from pennresp.constants import N_BOOT, NOMINAL_BANDS, SEED  # noqa: E402
from pennresp.stats import holm, rng_for  # noqa: E402

CFG = json.load(open(os.path.join(ROOT, "config", "study_config.json")))
STEPS = ["00_checksums", "01_build", "02_controls_calibration", "03_nc2_nc3", "04_h1", "05_h2_h3_h4",
         "06_experimental_h5", "07_nc1_sensitivity", "08_summary"]


def now():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def jdump(obj, path):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, tuple):
            return list(o)
        raise TypeError(type(o))
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, default=conv)


class Run:
    def __init__(self, path):
        self.path = path
        os.makedirs(path, exist_ok=True)
        self.log = open(os.path.join(ROOT, "logs", os.path.basename(path) + ".log"), "a")

    def p(self, step, *parts):
        return os.path.join(self.path, step, *parts)

    def done(self, step):
        return os.path.exists(self.p(step, "DONE"))

    def start(self, step):
        d = self.p(step)
        if os.path.exists(d) and not self.done(step):
            os.rename(d, d + ".failed_" + now().replace(":", ""))
        os.makedirs(d, exist_ok=True)

    def finish(self, step, t0):
        with open(self.p(step, "DONE"), "w") as f:
            f.write(f"{now()} runtime_s={time.time() - t0:.1f}\n")

    def say(self, msg):
        line = f"[{now()}] {msg}"
        print(line, flush=True)
        self.log.write(line + "\n")
        self.log.flush()


def load_table(run):
    df = pd.read_csv(run.p("01_build", "analysis_table.csv.gz"))
    pops = {k: df[k].astype(bool) for k in df.columns if k.startswith("pop__")}
    pops = {k[5:]: v for k, v in pops.items()}
    return df, pops


def load_bands(run):
    return {k: tuple(v) for k, v in json.load(open(run.p("02_controls_calibration", "calibrated_bands.json")))
            ["bands"].items()}


# ------------------------------------------------------------------ steps
def step00(run):
    out = {"timestamp": now(), "inputs": {}}
    for k, v in CFG["inputs"].items():
        got = sha256(os.path.join(ROOT, v["path"]))
        out["inputs"][k] = {"path": v["path"], "expected": v["sha256"], "observed": got, "match": got == v["sha256"]}
        if got != v["sha256"]:
            raise SystemExit(f"checksum mismatch for {k}: abort (protocol §1)")
    import matplotlib
    import scipy
    import yaml
    out["environment"] = {"python": sys.version, "platform": platform.platform(), "machine": platform.machine(),
                          "processor": platform.processor(), "numpy": np.__version__, "scipy": scipy.__version__,
                          "pandas": pd.__version__, "matplotlib": matplotlib.__version__, "pyyaml": yaml.__version__,
                          "seed": SEED, "n_boot": N_BOOT}
    jdump(out, run.p("00_checksums", "checksums_and_env.json"))
    frz = subprocess.run(["shasum", "-a", "256", "-c", "FREEZE_HASHES.txt"], cwd=os.path.join(ROOT, "research"),
                         capture_output=True, text=True)
    with open(run.p("00_checksums", "freeze_hash_check.txt"), "w") as f:
        f.write(frz.stdout + frz.stderr)
    run.say("checksums OK; freeze hash check:\n" + frz.stdout.strip())


def step01(run):
    recs = jarvis.load_raw(os.path.join(ROOT, CFG["inputs"]["jarvis"]["path"]))
    n_all = len(recs)
    df = jarvis.build_table(recs)
    del recs
    flow, _ = jarvis.inclusion_flow(df, n_all)
    pops = jarvis.populations(df)
    for k, v in pops.items():
        df["pop__" + k] = v.values
    df.to_csv(run.p("01_build", "analysis_table.csv.gz"), index=False, compression="gzip")
    flow.to_csv(run.p("01_build", "inclusion_flow.csv"), index=False)
    counts = {k: {"n": int(v.sum()), "n_formulas": int(df.loc[v, "formula"].nunique())} for k, v in pops.items()}
    f = jarvis.flags(df)
    pre = f["I2"] & f["I3"] & f["I4"] & f["I5"]
    counts["Delta_negative_after_I5"] = int((pre & (df["Delta"] < 0)).sum())
    jdump(counts, run.p("01_build", "population_counts.json"))
    run.say("inclusion flow:\n" + flow.to_string(index=False))
    run.say("populations: " + json.dumps(counts))


def step02(run):
    pc = CFG["pc1"]
    so = controls.single_oscillator_check()
    so.to_csv(run.p("02_controls_calibration", "single_oscillator_check_SYNTHETIC.csv"), index=False)
    from pennresp.physics import plasma_energy
    si = float(plasma_energy(32, 5.431 ** 3))
    t = time.time()
    p1 = controls.pc1(rng_for("PC1"), replicates=pc["replicates"], n=pc["n"], n_clusters=pc["n_clusters"],
                      n_boot=pc["boot"])
    p1.to_csv(run.p("02_controls_calibration", "pc1_replicates_SYNTHETIC.csv.gz"), index=False, compression="gzip")
    s1 = p1.groupby("p_true").agg(mean_p_hat=("p_hat", "mean"), sd_p_hat=("p_hat", "std"),
                                  coverage=("covered", "mean"), mean_ci_width=("ci_hi", "mean")).reset_index()
    s1["mean_ci_width"] = (p1["ci_hi"] - p1["ci_lo"]).groupby(p1["p_true"]).mean().values
    s1["bias"] = s1["mean_p_hat"] - s1["p_true"]
    s1["pass"] = (s1["bias"].abs() < 0.05) & s1["coverage"].between(0.92, 0.98)
    s1.to_csv(run.p("02_controls_calibration", "pc1_summary_SYNTHETIC.csv"), index=False)
    run.say(f"PC1 done in {time.time() - t:.0f}s:\n{s1.to_string(index=False)}")
    t = time.time()
    p2 = controls.pc2(rng_for("PC2"), n_spectra=CFG["pc2"]["n_spectra"], grid_max=CFG["pc2"]["grid_max_eV"],
                      grid_points=CFG["pc2"]["grid_points"], deltas=tuple(CFG["pc2"]["deltas_eV"]))
    p2.to_csv(run.p("02_controls_calibration", "pc2_spectra_SYNTHETIC.csv.gz"), index=False, compression="gzip")
    cal = controls.calibrate_bands(p2["c"].values)
    per = {f"L{k}": {"c10": float(p2.loc[p2.limit == k, "c"].quantile(0.1)),
                     "c50": float(p2.loc[p2.limit == k, "c"].quantile(0.5)),
                     "c90": float(p2.loc[p2.limit == k, "c"].quantile(0.9))} for k in (1, 2, 3)}
    cal.update({"label": "derived from SYNTHETIC spectra (PC2)", "timestamp_utc": now(), "nominal_bands": NOMINAL_BANDS,
                "per_limit_c_percentiles": per, "c_pooled_median": float(p2["c"].median()),
                "c_first_order_median": float(p2.drop_duplicates("spectrum")["c_first_order"].median()),
                "single_oscillator_max_abs_error": float((so["p_hat"] - so["limit"]).abs().max()),
                "si_plasma_energy_eV": si, "si_check_pass": abs(si - 16.6) <= 0.1,
                "pc1_pass_all": bool(s1["pass"].all()), "n_values": int(len(p2))})
    jdump(cal, run.p("02_controls_calibration", "calibrated_bands.json"))
    frozen = os.path.join(ROOT, "results", "calibrated_bands.json")
    if not os.path.exists(frozen):
        jdump(cal, frozen)
        h = sha256(frozen)
        with open(os.path.join(ROOT, "results", "calibrated_bands.sha256"), "w") as f:
            f.write(f"{h}  results/calibrated_bands.json  frozen {now()}\n")
        run.say(f"PC2 done in {time.time() - t:.0f}s; bands {cal['bands']}; frozen sha256 {h}")
    else:
        ref = json.load(open(frozen))
        same = all(np.allclose(ref["bands"][k], cal["bands"][k], rtol=0, atol=1e-12) for k in ref["bands"])
        with open(run.p("02_controls_calibration", "comparison_with_frozen_bands.txt"), "w") as f:
            f.write(f"frozen file kept unchanged; bands identical to frozen: {same}\n")
        run.say(f"PC2 done in {time.time() - t:.0f}s; bands {cal['bands']}; identical to frozen file: {same}")
        if not same:
            raise SystemExit("PC2 bands differ from the frozen calibration: abort")


def step03(run):
    df, pops = load_table(run)
    r2 = analysis.nc2(df[pops["P_placebo"]])
    r3 = analysis.nc3(df[pops["P_all"]])
    jdump({"NC2": r2, "NC3": r3}, run.p("03_nc2_nc3", "nc2_nc3.json"))
    run.say(f"NC2 {r2}\nNC3 {r3}")


def step04(run):
    df, pops = load_table(run)
    bands = load_bands(run)
    dL = df[pops["P_L"]]
    res, infl, resid = analysis.h1(dL, bands)
    jdump(res, run.p("04_h1", "h1.json"))
    infl.to_csv(run.p("04_h1", "h1_influential_cooks.csv"), index=False)
    dL.assign(resid=resid)[["jid", "formula", "family", "Eg_O", "Eg_M", "Delta", "eps_O", "eps_M", "hbar_wp_A",
                            "E_P", "EgO_over_EP", "u", "y", "resid"]].to_csv(run.p("04_h1", "h1_points.csv"),
                                                                                index=False)
    run.say("H1: " + json.dumps(res, default=str))


def step05(run):
    df, pops = load_table(run)
    d = df[pops["P_all"]].copy()
    d["pop_L"] = pops["P_L"][pops["P_all"]].values
    d["pop_F"] = pops["P_F"][pops["P_all"]].values
    out, bdf, h3t = analysis.h2_h3_h4(d)
    out["decision_H2"] = analysis.decide_h2(out)
    out["decision_H3"] = analysis.decide_h3(out)
    out["decision_H4"] = analysis.decide_h4(out)
    out["implied_D_PF"] = analysis.implied_D(d[d["pop_F"]], out["point"]["p_L"])
    jdump(out, run.p("05_h2_h3_h4", "h2_h3_h4.json"))
    bdf.to_csv(run.p("05_h2_h3_h4", "bootstrap_draws.csv.gz"), index=False, compression="gzip")
    h3t.to_csv(run.p("05_h2_h3_h4", "h3_points.csv"), index=False)
    run.say("H2-H4: " + json.dumps({k: out[k] for k in ("point", "decision_H2", "decision_H3", "decision_H4")},
                                   default=str))


def step06(run):
    df, pops = load_table(run)
    bands = load_bands(run)
    P_all = df[pops["P_all"]]
    v11 = bool(CFG.get("rii_integrity_fixes_v1_1", False))
    run.say(f"experimental arm implementation: {'v1.1 (AMENDMENTS A-18..A-20)' if v11 else 'v1.0 literal'}")
    pages = experimental.page_table(os.path.join(ROOT, CFG["inputs"]["rii"]["path"]), v11=v11)
    pages.drop(columns=["_src"]).to_csv(run.p("06_experimental_h5", "rii_pages_screen.csv"), index=False)
    pr, un, mats = experimental.match_and_extract(pages, P_all, v11=v11)
    pr.to_csv(run.p("06_experimental_h5", "rii_page_matches.csv"), index=False)
    un.to_csv(run.p("06_experimental_h5", "rii_units.csv"), index=False)
    mb = experimental.matbench_gaps(os.path.join(ROOT, CFG["inputs"]["matbench"]["path"]))
    e = mats.merge(P_all[["jid", "eps_O", "eps_M", "Eg_O", "Eg_M", "E_P", "u", "y", "hbar_wp_A", "family",
                          "is_light"]], on="jid", how="left").merge(mb, on="formula", how="left")
    e.loc[~(e["Eg_V1"] > 0), "Eg_V1"] = np.nan
    jsonl = json.load(open(run.p("04_h1", "h1.json")))
    pL = jsonl["p_hat"]
    out, bdf, e2 = analysis.h5(P_all, e, pL, bands)
    out["decision_H5"] = analysis.decide_h5(out, bands)
    bl, preds = analysis.baselines(e2, pL)
    e2.to_csv(run.p("06_experimental_h5", "experimental_matches.csv"), index=False)
    bl.to_csv(run.p("06_experimental_h5", "baselines_mdare.csv"), index=False)
    preds.to_csv(run.p("06_experimental_h5", "baseline_predictions.csv"), index=False)
    bdf.to_csv(run.p("06_experimental_h5", "h5_bootstrap_draws.csv.gz"), index=False, compression="gzip")
    flow = {"implementation": "v1.1" if v11 else "v1.0", "pages_main_shelf": len(pages),
            "flag_data_path_mismatch": int(pages["flag_data_path_mismatch"].sum()),
            "flag_computed_divider": int(pages["flag_computed_divider"].sum()), "excl_divider": int(pages["excl_divider"].sum()),
            "excl_page_text": int(pages["excl_page_text"].sum()),
            "excl_temperature": int(pages["excl_temperature"].sum()),
            "excl_carbon_not_diamond": int(pages["excl_carbon_not_diamond"].sum()),
            "excl_no_formula": int(pages["excl_no_formula"].sum()),
            "match_status": pr["match_status"].value_counts().to_dict(),
            "extract_status": pr["extract_status"].value_counts().to_dict() if "extract_status" in pr else {},
            "unit_status": un["status"].value_counts().to_dict(), "materials": len(mats),
            "formulas": int(mats["formula"].nunique()), "with_V1_gap": int(e["Eg_V1"].notna().sum())}
    out["flow"] = flow
    jdump(out, run.p("06_experimental_h5", "h5.json"))
    run.say("experimental flow: " + json.dumps(flow, default=str))
    run.say("H5: " + json.dumps({k: out[k] for k in ("point", "ci95", "decision_H5")}, default=str))
    run.say("baselines:\n" + bl.to_string(index=False))


def step07(run):
    df, pops = load_table(run)
    bands = load_bands(run)
    exp_jids = set(pd.read_csv(run.p("06_experimental_h5", "experimental_matches.csv"))["jid"])
    n1 = []
    for nm in ("P_L", "P_all"):
        r, dist = analysis.nc1(df[pops[nm]], nm)
        n1.append(r)
        dist.to_csv(run.p("07_nc1_sensitivity", f"nc1_permutations_{nm}.csv.gz"), index=False, compression="gzip")
    pd.DataFrame(n1).to_csv(run.p("07_nc1_sensitivity", "nc1_summary.csv"), index=False)
    run.say("NC1:\n" + pd.DataFrame(n1).to_string(index=False))
    sens = analysis.sensitivity(df, pops, bands, exp_jids)
    sens.to_csv(run.p("07_nc1_sensitivity", "sensitivity.csv"), index=False)
    run.say("sensitivity:\n" + sens[["analysis", "n", "p_hat", "ci_lo", "ci_hi", "L2_relation"]].to_string(index=False))
    het, trend = analysis.heterogeneity(df, pops)
    het.to_csv(run.p("07_nc1_sensitivity", "heterogeneity_S12.csv"), index=False)
    jdump(trend, run.p("07_nc1_sensitivity", "heterogeneity_trend.json"))
    run.say("S12:\n" + het[["analysis", "n", "p_hat", "ci_lo", "ci_hi"]].to_string(index=False) + "\n" + str(trend))


def step08(run):
    h1 = json.load(open(run.p("04_h1", "h1.json")))
    h24 = json.load(open(run.p("05_h2_h3_h4", "h2_h3_h4.json")))
    h5 = json.load(open(run.p("06_experimental_h5", "h5.json")))
    pv = {"H2": h24["p_H2_two_sided"], "H3": h24["p_H3_one_sided_less"], "H4": h24["p_H4_IUT"],
          "H5": h5["p_H5_one_sided"]}
    adj = holm(pv)
    rules = {"H2": h24["decision_H2"], "H3": h24["decision_H3"], "H4": h24["decision_H4"], "H5": h5["decision_H5"]}
    final = {}
    for k in pv:
        r = rules[k]
        if r.startswith("supported") and adj[k] >= 0.05:
            final[k] = "inconclusive (multiplicity: rule met but Holm-adjusted p >= 0.05)"
        else:
            final[k] = r
    out = {"H1": {"decision": h1["decision"], "p_hat": h1["p_hat"], "ci": [h1["ci_lo"], h1["ci_hi"]]},
           "raw_p": pv, "holm_p": adj, "rule_decisions": rules, "final_decisions": final,
           "timestamp": now()}
    jdump(out, run.p("08_summary", "decisions.json"))
    run.say("decisions: " + json.dumps(out, indent=1))


FUN = dict(zip(STEPS, [step00, step01, step02, step03, step04, step05, step06, step07, step08]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resume")
    ap.add_argument("--until")
    a = ap.parse_args()
    path = a.resume or os.path.join(ROOT, CFG["outputs"]["raw_root"], "run_" + now().replace(":", "").replace("-", ""))
    run = Run(os.path.abspath(path))
    run.say(f"run dir {run.path}")
    for s in STEPS:
        if run.done(s):
            run.say(f"skip {s} (DONE)")
        else:
            run.start(s)
            t0 = time.time()
            run.say(f"start {s}")
            try:
                FUN[s](run)
            except SystemExit:
                raise
            except Exception:
                run.say(f"FAILED {s}:\n{traceback.format_exc()}")
                raise
            run.finish(s, t0)
            run.say(f"done {s} in {time.time() - t0:.1f}s")
        if a.until and s == a.until:
            break


if __name__ == "__main__":
    main()
