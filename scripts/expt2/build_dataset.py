"""A-38 step 2: build the expanded experimental set (research/AMENDMENT_A38_experimental_expansion.md §1-4).

Run: OMP_NUM_THREADS=1 .venv/bin/python -I scripts/expt2/build_dataset.py
Writes results/revision/experiment/build/*.csv|json. Uses src/pennresp unchanged (imported, not edited).
"""
import collections
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "expt2"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pennresp import physics  # noqa: E402
from pennresp.chem import parse_formula, reduced_formula_from_counts  # noqa: E402
from pennresp.constants import HC_EV_UM  # noqa: E402
from pennresp.experimental import matbench_gaps, page_table  # noqa: E402
from pennresp.rii import RIITar, extract_eps, keyword_spgs, page_n_source  # noqa: E402
from xlsx_read import read_xlsx  # noqa: E402

MODE = os.environ.get("A38_MODE", "A38a")   # "A38a" (primary, research/AMENDMENT_A38a_*) or "asfrozen" (A-38 as written)
assert MODE in ("A38a", "asfrozen")
OUT = ROOT / "results/revision/experiment" / ("build" if MODE == "A38a" else "build_asfrozen")
OUT.mkdir(parents=True, exist_ok=True)
RII_TAR = ROOT / "data/raw/refractiveindex_info/rii-db-e6d15e364f70de1cad8a96a20f75689f2fba8b21.tar.gz"
SH17 = ROOT / "data/raw/expt2_sources/shannon2017/6144Table.xlsx"
NZ = ROOT / "data/raw/expt2_sources/nezamabadi2025"
TABLE = ROOT / "results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz"
MATBENCH = ROOT / "data/raw/matbench_expt_gap/matbench_expt_gap.json.gz"

LAM_D_UM = 0.5893
E_D = HC_EV_UM / LAM_D_UM          # 2.10393 eV
VOL_TOL = 0.07                     # |ln V ratio| compatible
VOL_MARGIN = 0.02                  # best must beat second by this
INSENS = 0.05                      # eps_O, eps_M spread for P-insensitive
NEAR_STOICH = 0.02                 # half L1 atom-fraction distance
F_Q2, F_MIN = 0.85, 0.70           # correction-factor tiers
flow = collections.OrderedDict()

# ---------------------------------------------------------------- JARVIS P_all and gaps
d = pd.read_csv(TABLE)
pall = d[d["pop__P_all"].astype(bool)].copy()
pall["vpa"] = pall["V"] / pall["nat"]
# A-38a correction 1: the derived table stores icsd as True/False
pall["has_icsd"] = pall["icsd"].astype(str).str.strip().str.lower() == "true"
JALL = pd.read_csv(ROOT / "results/revision/experiment/build/jarvis_all_entries.csv.gz")
GS_MIN = JALL.groupby("formula")["E_form"].min()
GS_TOL = 0.025  # eV/atom, A-38a rule 3
XSRC = {}       # formula -> set of jids assigned by volume in SH17/NZ25 (A-38a rule 4); filled before RII
by_formula = {f: g for f, g in pall.groupby("formula")}
mb = matbench_gaps(MATBENCH).set_index("formula")
flow["P_all_entries"] = len(pall)
flow["mode"] = MODE


def spg_class(spg):
    if spg >= 195:
        return "cubic"
    if spg >= 75:
        return "uniaxial"
    return "biaxial"


def assign_polymorph(formula, text, optical=None, vm=None, apf=None):
    """A-38 §3 steps 1-5. Returns dict(status, jid, rule, n_cand, v_best, v_second)."""
    cands = by_formula.get(formula)
    if cands is None:
        return {"status": "formula_not_in_P_all"}
    out = {"n_cand0": len(cands)}
    allowed, kws, conflict = keyword_spgs(text or "")
    if conflict:
        return {**out, "status": "keyword_conflict", "keywords": ";".join(kws)}
    rule = []
    if allowed:
        cands = cands[cands["spg"].isin(allowed)]
        rule.append("keyword")
        if len(cands) == 0:
            return {**out, "status": "keyword_spg_not_in_P_all", "keywords": ";".join(kws)}
    if optical:
        cands = cands[cands["spg"].map(spg_class) == optical]
        rule.append("optical")
        if len(cands) == 0:
            return {**out, "status": "optical_class_not_in_P_all"}
    out["cand_jids_pre_icsd"] = list(cands["jid"])
    if cands["has_icsd"].any():
        cands = cands[cands["has_icsd"]]
        rule.append("icsd")
    out["n_cand_pre_volume"] = len(cands)
    v = None
    if vm is not None and np.isfinite(vm) and vm > 0 and apf:
        v = np.log(cands["vpa"].values * apf / vm)
        order = np.argsort(np.abs(v))
        cands = cands.iloc[order]
        v = v[order]
        ok = np.abs(v) <= VOL_TOL
        out["v_best"] = float(v[0])
        out["v_second"] = float(v[1]) if len(v) > 1 else np.nan
        if not ok.any():
            return {**out, "status": "observed_polymorph_absent", "rule": "+".join(rule + ["volume"])}
        cands, v = cands[ok], v[ok]
        rule.append("volume")
        if len(cands) == 1 or (abs(v[1]) - abs(v[0]) >= VOL_MARGIN):
            return {**out, "status": "matched", "pstat": "P-resolved", "jid": cands.iloc[0]["jid"],
                    "rule": "+".join(rule), "n_cand_final": len(cands)}
    else:
        cands = cands.sort_values("E_form")
        if len(cands) == 1:
            return {**out, "status": "matched", "pstat": "P-resolved", "jid": cands.iloc[0]["jid"],
                    "rule": "+".join(rule + ["single"]), "n_cand_final": 1}
    eo, em = cands["eps_O"], cands["eps_M"]
    insens = (eo.max() / eo.min() - 1 <= INSENS) and (em.max() / em.min() - 1 <= INSENS)
    pick = cands.iloc[0]  # best |v| or lowest E_form
    return {**out, "status": "matched", "pstat": "P-insensitive" if insens else "P-ambiguous",
            "jid": pick["jid"], "rule": "+".join(rule + ["first_of_" + str(len(cands))]),
            "n_cand_final": len(cands), "eps_O_spread": float(eo.max() / eo.min() - 1),
            "eps_M_spread": float(em.max() / em.min() - 1)}


def assign_a38a(formula, text, optical=None, vm=None, apf=None):
    """A-38 §3 plus, in MODE A38a, the A-38a rules 3 (ground-state check) and 4 (cross-source volume)."""
    a = assign_polymorph(formula, text, optical=optical, vm=vm, apf=apf)
    if MODE != "A38a" or a["status"] not in ("matched",):
        return a
    rule = a.get("rule", "") or ""
    if "keyword" in rule or "volume" in rule:
        return a
    xs = XSRC.get(formula, set())
    if len(xs) == 1 and next(iter(xs)) in a.get("cand_jids_pre_icsd", []):
        return {**a, "jid": next(iter(xs)), "pstat": "P-resolved", "rule": rule + "+cross_source_volume"}
    ef = float(pall.set_index("jid").loc[a["jid"], "E_form"])
    if formula in GS_MIN.index and ef - float(GS_MIN[formula]) > GS_TOL:
        return {**a, "pstat": "P-ambiguous", "rule": rule + "+gs_flag", "dE_gs": ef - float(GS_MIN[formula])}
    return a


# ---------------------------------------------------------------- formula parsing (SH17, NZ25)
DOTS = r"[·•⋅∙]"


def clean_formula(s):
    s = s.replace("\xa0", " ").replace(" ", " ").strip()
    s = s.replace("[", "(").replace("]", ")").replace("{", "(").replace("}", ")")
    s = re.sub(r"([A-Z][a-z]?)[0-9]?\s?[2-6]?[+-](?=[0-9.(A-Z\s·•⋅∙)]|$)", r"\1", s)  # Fe3+2 -> Fe2
    s = s.replace("Alt", "Al")
    s = re.sub(r"Vac[0-9.]*", "", s)
    return s


def parse_specimen(s):
    s = clean_formula(s)
    if not s:
        raise ValueError("empty")
    tot = collections.Counter()
    for p in re.split(DOTS, s):
        p = p.strip()
        if not p:
            continue
        m = re.match(r"^([0-9.]+)\s*([A-Z(].*)$", p)
        k, body = (float(m.group(1)), m.group(2)) if m else (1.0, p)
        for e, val in parse_formula(body.replace(" ", "")).items():
            tot[e] += float(val) * k
    if not tot or any(v <= 0 for v in tot.values()):
        raise ValueError(s)
    return dict(tot)


def atom_fraction_distance(a, b):
    sa, sb = sum(a.values()), sum(b.values())
    els = set(a) | set(b)
    return 0.5 * sum(abs(a.get(e, 0) / sa - b.get(e, 0) / sb) for e in els)


def fnum(x):
    try:
        v = float(str(x).replace("−", "-").strip())
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


# ---------------------------------------------------------------- SH17 rows
names, rows = read_xlsx(SH17)
sh = []
for rnum, c in rows[3:]:
    c = c + [""] * (24 - len(c))
    nD = fnum(c[10])
    if not np.isfinite(nD):
        continue
    rec = {"source": "SH17", "ref": f"6144Table.xlsx row {rnum}", "meas": c[0].strip(), "ideal": c[1].strip(),
           "name": c[2].strip(), "notes": c[5].strip(), "locality": c[6].strip(), "nx": fnum(c[7]), "ny": fnum(c[8]),
           "nz": fnum(c[9]), "nD_mean": nD, "Vm": fnum(c[15])}
    meas = c[0].replace("\xa0", " ").strip()
    mt = re.search(r"-(alpha|beta|gamma|delta)\s*$", meas)
    if mt:  # A-38a correction 2: polymorph tag goes to the name text
        meas = meas[:mt.start()]
        rec["name"] = (rec["name"] + " " + mt.group(1)).strip()
    try:
        comp = parse_specimen(meas)
        fm = reduced_formula_from_counts(comp)
    except Exception:
        comp, fm = None, None
    try:
        icomp = parse_specimen(c[1]) if c[1].strip() else None
        fi = reduced_formula_from_counts(icomp) if icomp else None
    except Exception:
        icomp, fi = None, None
    rec["formula_meas"], rec["formula_ideal"] = fm, fi
    if comp is None:
        rec["stage"] = "parse_fail_measured"
    elif fm in by_formula:
        rec["stage"], rec["formula"], rec["stoich"] = "formula_in_P_all", fm, "stoichiometric"
    elif fi in by_formula and icomp is not None:
        dist = atom_fraction_distance(comp, icomp)
        rec["comp_distance"] = dist
        if dist <= NEAR_STOICH:
            rec["stage"], rec["formula"], rec["stoich"] = "formula_in_P_all", fi, "near_stoichiometric"
        else:
            rec["stage"] = "nonstoichiometric_specimen"
    else:
        rec["stage"] = "formula_not_in_P_all"
    if rec["stage"] == "formula_in_P_all":
        spec = comp if rec["stoich"] == "stoichiometric" else icomp
        apf = sum(spec.values())
        trio = [rec["nx"], rec["ny"], rec["nz"]]
        optical = None
        if all(np.isfinite(trio)):
            ne = len(set(trio))
            optical = {1: "cubic", 2: "uniaxial", 3: "biaxial"}[ne]
            rec["eps_D"] = float(np.mean(np.square(trio)))
            rec["mean_n_only"] = False
        else:
            rec["eps_D"] = nD ** 2
            rec["mean_n_only"] = True
        rec["optical"] = optical
        a = assign_a38a(rec["formula"], rec["name"] + " " + rec["notes"], optical=optical, vm=rec["Vm"], apf=apf)
        rec.update({"match_status": a["status"], "pstat": a.get("pstat"), "jid": a.get("jid"), "p_rule": a.get("rule"),
                    "v_best": a.get("v_best"), "v_second": a.get("v_second"), "n_cand0": a.get("n_cand0"),
                    "n_cand_final": a.get("n_cand_final")})
    sh.append(rec)
sh = pd.DataFrame(sh)
sh.to_csv(OUT / "shannon2017_rows.csv", index=False)
flow["SH17_rows_with_nD"] = len(sh)
flow["SH17_stage"] = sh["stage"].value_counts().to_dict()
flow["SH17_stoich_in_P_all"] = sh["stoich"].value_counts().to_dict()
flow["SH17_match_status"] = sh["match_status"].value_counts().to_dict()
flow["SH17_pstat"] = sh["pstat"].value_counts().to_dict()

# ---------------------------------------------------------------- NZ25 rows (Tables 2 and 3)
nz = []
for tab, ncol, vcol, refcol in (("t02", 1, 2, 5), ("t03", 1, 2, 7)):
    _, rws = read_xlsx(NZ / f"ejm-37-889-2025-{tab}.xlsx")
    for rnum, c in rws[1:]:
        c = c + [""] * 8
        n = fnum(c[ncol])
        if not np.isfinite(n):
            continue
        raw = c[0].strip()
        rec = {"source": "NZ25", "ref": f"ejm-37-889-2025-{tab}.xlsx row {rnum}", "meas": raw, "name": raw,
               "nD_mean": n, "Vm": fnum(c[vcol]), "lit_ref": c[refcol]}
        s = re.sub(r"-[^\s]*$", "", raw)            # drop polymorph tags such as -α
        s = re.sub(r"(?<=[0-9)A-Za-z])[a-z]$", "", s) if not re.search(r"[A-Z][a-z]$", s) else s
        comp = None
        for cand in (s, re.sub(r"[a-z]$", "", s)):
            try:
                comp = parse_specimen(cand)
                break
            except Exception:
                continue
        if comp is None:
            rec["stage"] = "parse_fail_measured"
            nz.append(rec)
            continue
        f = reduced_formula_from_counts(comp)
        rec["formula_meas"] = f
        if f not in by_formula:
            rec["stage"] = "formula_not_in_P_all"
            nz.append(rec)
            continue
        rec.update({"stage": "formula_in_P_all", "formula": f, "stoich": "stoichiometric", "eps_D": n ** 2,
                    "mean_n_only": True})
        a = assign_a38a(f, raw, optical=None, vm=rec["Vm"], apf=sum(comp.values()))
        rec.update({"match_status": a["status"], "pstat": a.get("pstat"), "jid": a.get("jid"), "p_rule": a.get("rule"),
                    "v_best": a.get("v_best"), "v_second": a.get("v_second"), "n_cand0": a.get("n_cand0"),
                    "n_cand_final": a.get("n_cand_final")})
        nz.append(rec)
nz = pd.DataFrame(nz)
nz.to_csv(OUT / "nezamabadi2025_rows.csv", index=False)
flow["NZ25_rows_with_n"] = len(nz)
flow["NZ25_stage"] = nz["stage"].value_counts().to_dict()
flow["NZ25_match_status"] = nz["match_status"].value_counts().to_dict() if "match_status" in nz else {}
flow["NZ25_pstat"] = nz["pstat"].value_counts().to_dict() if "pstat" in nz else {}


# ---------------------------------------------------------------- A-38a rule 4: cross-source volume map, second pass
def _volume_map(frames):
    m = collections.defaultdict(set)
    for df in frames:
        if "match_status" not in df:
            continue
        ok = df[(df["match_status"] == "matched") & (df["pstat"] == "P-resolved") &
                df["p_rule"].astype(str).str.contains("volume")]
        for f, j in zip(ok["formula"], ok["jid"]):
            m[f].add(j)
    return m


if MODE == "A38a":
    XSRC.update(_volume_map([sh, nz]))
    for df in (sh, nz):
        redo = df.index[(df.get("match_status") == "matched") &
                        ~df["p_rule"].astype(str).str.contains("keyword|volume")]
        for i in redo:
            r = df.loc[i]
            a = assign_a38a(r["formula"], str(r["name"]) + " " + str(r.get("notes", "") or ""),
                            optical=r.get("optical") if isinstance(r.get("optical"), str) else None,
                            vm=None, apf=None)
            for k, col in (("pstat", "pstat"), ("jid", "jid"), ("rule", "p_rule")):
                df.at[i, col] = a.get(k)
    sh.to_csv(OUT / "shannon2017_rows.csv", index=False)
    nz.to_csv(OUT / "nezamabadi2025_rows.csv", index=False)
    flow["SH17_pstat"] = sh["pstat"].value_counts().to_dict()
    flow["NZ25_pstat"] = nz["pstat"].value_counts().to_dict()
flow["cross_source_volume_formulas"] = {f: sorted(v) for f, v in XSRC.items()}

# ---------------------------------------------------------------- RII (routes R1 and R2)
def n_at(src, lam_um):
    if src is None:
        return np.nan
    if src[0] == "formula":
        _, ft, co, (lmin, lmax) = src
        if ft == 6 or not (lmin <= lam_um <= lmax):
            return np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            n = physics.rii_formula_n(ft, co, np.array([lam_um]))
        n = float(np.asarray(n).ravel()[0])
        return n if np.isfinite(n) and n > 1 else np.nan
    lam, nn = src[1], src[2]
    if not (lam.min() <= lam_um <= lam.max()):
        return np.nan
    o = np.argsort(lam)
    n = float(np.interp(lam_um, lam[o], nn[o]))
    return n if n > 1 else np.nan


pages = page_table(str(RII_TAR), v11=True)
flow["rii_pages_main_shelf"] = len(pages)
excl = (pages["excl_divider"] | pages["excl_page_text"] | pages["excl_temperature"] | pages["excl_carbon_not_diamond"]
        | pages["excl_no_formula"] | pages["flag_data_path_mismatch"] | pages["flag_computed_divider"])
elig = pages[~excl].copy()
flow["rii_pages_eligible_after_screen"] = len(elig)
recs = []
for i, r in elig.iterrows():
    text = " ".join([r["book_name"], r["page"], r["page_name"], r["divider"], r["comments"]])
    optical = {"uni": "uniaxial", "bi": "biaxial"}.get(r["aniso_kind"])
    a = assign_a38a(r["formula"], text, optical=optical)
    rec = {"row": i, "book": r["book"], "page": r["page"], "data": r["data"], "formula": r["formula"],
           "aniso_base": r["aniso_base"], "aniso_kind": r["aniso_kind"], "aniso_comp": r["aniso_comp"],
           "match_status": a["status"], "pstat": a.get("pstat"), "jid": a.get("jid"), "p_rule": a.get("rule"),
           "n_cand0": a.get("n_cand0"), "n_cand_final": a.get("n_cand_final")}
    if a["status"] == "matched":
        row = pall.set_index("jid").loc[a["jid"]]
        ex = extract_eps(r["_src"], E_ref=float(row["Eg_M"]))
        rec.update({"extract_status": ex["status"], "eps_wdd": ex.get("eps_static", np.nan),
                    "E0_wdd": ex.get("E0", np.nan), "r2": ex.get("r2", np.nan),
                    "n_589": n_at(r["_src"], LAM_D_UM)})
    recs.append(rec)
rp = pd.DataFrame(recs)
rp.to_csv(OUT / "rii_pages.csv", index=False)
flow["rii_page_match_status"] = rp["match_status"].value_counts().to_dict()
flow["rii_page_pstat"] = rp["pstat"].value_counts().to_dict()
flow["rii_page_extract_status"] = rp["extract_status"].value_counts().to_dict()

# units: isotropic page, or uniaxial/biaxial set combined
units = []
ok = rp[rp["match_status"] == "matched"]
for (book, base, jid), g in ok.groupby(["book", "aniso_base", "jid"], dropna=False):
    pst = g["pstat"].iloc[0]
    for _, r in g[g["aniso_kind"] == "iso"].iterrows():
        e_d = r["n_589"] ** 2 if np.isfinite(r["n_589"]) else np.nan
        units.append({"source": "RII", "ref": f"{book}/{r['page']}", "jid": jid, "kind": "iso", "pstat": r["pstat"],
                      "p_rule": r["p_rule"], "r1_status": r["extract_status"],
                      "eps_r1": r["eps_wdd"] if r["extract_status"] == "ok" else np.nan,
                      "E0_wdd": r["E0_wdd"] if r["extract_status"] == "ok" else np.nan, "eps_D": e_d})
    an = g[g["aniso_kind"] != "iso"]
    if len(an) == 0:
        continue
    kind = "uni" if set(an["aniso_kind"]) == {"uni"} else "bi"
    need = {"o", "e"} if kind == "uni" else {"a", "b", "c"}
    comps = {r["aniso_comp"]: r for _, r in an.iterrows()}
    refs = f"{book}/" + ";".join(sorted(an["page"]))
    if set(comps) != need:
        units.append({"source": "RII", "ref": refs, "jid": jid, "kind": kind, "pstat": pst, "p_rule": an["p_rule"].iloc[0],
                      "r1_status": "unpaired_anisotropic", "eps_r1": np.nan, "E0_wdd": np.nan, "eps_D": np.nan})
        continue
    w = {"o": 2 / 3, "e": 1 / 3} if kind == "uni" else {"a": 1 / 3, "b": 1 / 3, "c": 1 / 3}
    sts = [comps[c]["extract_status"] for c in sorted(need)]
    r1ok = all(s == "ok" for s in sts)
    eps_r1 = sum(w[c] * comps[c]["eps_wdd"] for c in need) if r1ok else np.nan
    e0 = float(np.mean([comps[c]["E0_wdd"] for c in need])) if r1ok else np.nan
    nd = [comps[c]["n_589"] for c in need]
    eps_d = sum(w[c] * comps[c]["n_589"] ** 2 for c in need) if all(np.isfinite(nd)) else np.nan
    units.append({"source": "RII", "ref": refs, "jid": jid, "kind": kind, "pstat": pst, "p_rule": an["p_rule"].iloc[0],
                  "r1_status": "ok" if r1ok else "component_failed:" + ",".join(sorted(set(s for s in sts if s != "ok"))),
                  "eps_r1": eps_r1, "E0_wdd": e0, "eps_D": eps_d})
ru = pd.DataFrame(units)
ru["formula"] = ru["jid"].map(pall.set_index("jid")["formula"])
flow["rii_units"] = len(ru)
flow["rii_units_r1_status"] = ru["r1_status"].value_counts().to_dict()


def eg_ref(jid):
    row = pall.set_index("jid").loc[jid]
    f = row["formula"]
    if f in mb.index and mb.loc[f, "Eg_V1"] > 0:
        return float(mb.loc[f, "Eg_V1"]), "matbench"
    return float(row["Eg_M"]), "mbj"


ru[["Eg_ref", "Eg_ref_source"]] = [eg_ref(j) for j in ru["jid"]]

# ---------------------------------------------------------------- calibration of r (A-38 §2)
good_p = ru["pstat"].isin(["P-resolved", "P-insensitive"])
cal = ru[good_p & (ru["r1_status"] == "ok") & ru["eps_D"].notna()].copy()
cal["rho"] = (cal["eps_r1"] - 1) / (cal["eps_D"] - 1)
cal = cal[cal["rho"] < 1].copy()
cal["r_i"] = E_D / (cal["Eg_ref"] * np.sqrt(1 - cal["rho"]))
cal_mat = cal.groupby("jid").agg(formula=("formula", "first"), r_i=("r_i", "median"), rho=("rho", "median"),
                                 Eg_ref=("Eg_ref", "first"), Eg_ref_source=("Eg_ref_source", "first"),
                                 eps_r1=("eps_r1", "median"), eps_D=("eps_D", "median"), n_units=("ref", "count"),
                                 refs=("ref", lambda s: " | ".join(s))).reset_index()
cal_route = "rho"
if len(cal_mat) < 10:
    cal_route = "E0_wdd"
    c2 = ru[good_p & (ru["r1_status"] == "ok") & ru["E0_wdd"].notna()].copy()
    c2["r_i"] = c2["E0_wdd"] / c2["Eg_ref"]
    cal_mat = c2.groupby("jid").agg(formula=("formula", "first"), r_i=("r_i", "median")).reset_index()
r_cal = float(np.median(cal_mat["r_i"]))
r25, r75 = [float(x) for x in np.percentile(cal_mat["r_i"], [25, 75])]
# leave-one-formula-out validation of the correction
loo = []
if cal_route == "rho":
    for _, m in cal_mat.iterrows():
        r_lo = float(np.median(cal_mat.loc[cal_mat["formula"] != m["formula"], "r_i"]))
        f = 1 - (E_D / (r_lo * m["Eg_ref"])) ** 2
        pred = 1 + (m["eps_D"] - 1) * f
        loo.append({"jid": m["jid"], "formula": m["formula"], "r_loo": r_lo, "f": f, "eps_pred": pred,
                    "eps_wdd": m["eps_r1"], "eps_D": m["eps_D"],
                    "rel_err_epsm1": (pred - 1) / (m["eps_r1"] - 1) - 1,
                    "rel_err_epsm1_uncorrected": (m["eps_D"] - 1) / (m["eps_r1"] - 1) - 1})
loo = pd.DataFrame(loo)
cal_mat.to_csv(OUT / "calibration_materials.csv", index=False)
loo.to_csv(OUT / "calibration_loo.csv", index=False)
calib = {"route": cal_route, "E_D_eV": E_D, "r": r_cal, "r_p25": r25, "r_p75": r75, "n_materials": len(cal_mat),
         "n_formulas": int(cal_mat["formula"].nunique()),
         "loo_median_abs_rel_err_epsm1": float(np.median(np.abs(loo["rel_err_epsm1"]))) if len(loo) else None,
         "loo_median_rel_err_epsm1": float(np.median(loo["rel_err_epsm1"])) if len(loo) else None,
         "uncorrected_median_abs_rel_err_epsm1": float(np.median(np.abs(loo["rel_err_epsm1_uncorrected"])))
         if len(loo) else None,
         "uncorrected_median_rel_err_epsm1": float(np.median(loo["rel_err_epsm1_uncorrected"])) if len(loo) else None}
json.dump(calib, open(OUT / "calibration.json", "w"), indent=1)

# ---------------------------------------------------------------- unified units with tiers
U = []
for _, u in ru.iterrows():
    base = {"source": "RII", "ref": u["ref"], "jid": u["jid"], "pstat": u["pstat"], "p_rule": u["p_rule"],
            "stoich": "stoichiometric", "mean_n_only": False, "Eg_ref": u["Eg_ref"], "Eg_ref_source": u["Eg_ref_source"]}
    if u["r1_status"] == "ok":
        U.append({**base, "route": "R1", "eps_raw": u["eps_r1"], "eps_D": u["eps_D"]})
    if np.isfinite(u["eps_D"]):
        U.append({**base, "route": "R2_RII", "eps_D": u["eps_D"], "r1_status": u["r1_status"]})
for df, src in ((sh, "SH17"), (nz, "NZ25")):
    if "match_status" not in df:
        continue
    for _, s in df[df["match_status"] == "matched"].iterrows():
        e, srcg = eg_ref(s["jid"])
        U.append({"source": src, "ref": s["ref"], "jid": s["jid"], "pstat": s["pstat"], "p_rule": s["p_rule"],
                  "stoich": s["stoich"], "mean_n_only": bool(s["mean_n_only"]), "Eg_ref": e, "Eg_ref_source": srcg,
                  "route": "R2", "eps_D": s["eps_D"]})
U = pd.DataFrame(U)
U["formula"] = U["jid"].map(pall.set_index("jid")["formula"])


def correct(eps_d, eg, r):
    f = 1 - (E_D / (r * eg)) ** 2
    return 1 + (eps_d - 1) * f, f


isR2 = U["route"].str.startswith("R2")
for tag, r in (("", r_cal), ("_r25", r25), ("_r75", r75)):
    e, f = correct(U["eps_D"], U["Eg_ref"], r)
    U.loc[isR2, "eps" + tag] = e[isR2]
    U.loc[isR2, "f" + tag] = f[isR2]
U.loc[~isR2, "eps"] = U.loc[~isR2, "eps_raw"]
for tag in ("_r25", "_r75"):
    U.loc[~isR2, "eps" + tag] = U.loc[~isR2, "eps_raw"]
U.loc[isR2, "eps_uncorr"] = U.loc[isR2, "eps_D"]
U.loc[~isR2, "eps_uncorr"] = U.loc[~isR2, "eps_raw"]
U.loc[~isR2, "f"] = 1.0


def tier(u):
    if u["route"].startswith("R2") and u["f"] < F_MIN:
        return "excluded_correction_too_large"
    flagged = (u["pstat"] == "P-ambiguous") or (u["stoich"] == "near_stoichiometric") or \
        (u["route"].startswith("R2") and u["f"] < F_Q2)
    if flagged:
        return "Q3"
    return "Q1" if u["route"] == "R1" else "Q2"


U["tier"] = U.apply(tier, axis=1)
U.to_csv(OUT / "units_all.csv", index=False)
flow["units_by_source_route_tier"] = {f"{a}|{b}|{c}": int(n) for (a, b, c), n in
                                      U.groupby(["source", "route", "tier"]).size().items()}

# ---------------------------------------------------------------- per-crystal aggregation
h5_49 = pd.read_csv(ROOT / "results/raw/run_20261201T022312Z/06_experimental_h5/experimental_matches.csv")
jid49 = set(h5_49["jid"])
mats = []
for jid, g in U[U["tier"].isin(["Q1", "Q2", "Q3"])].groupby("jid"):
    row = pall.set_index("jid").loc[jid]
    rec = {"jid": jid, "formula": row["formula"], "spg": int(row["spg"])}
    for t in ("Q1", "Q2", "Q3"):
        gt = g[g["tier"] == t]
        rec[f"n_units_{t}"] = len(gt)
        rec[f"eps_{t}"] = float(np.median(gt["eps"])) if len(gt) else np.nan
    best = "Q1" if rec["n_units_Q1"] else ("Q2" if rec["n_units_Q2"] else "Q3")
    gb = g[g["tier"] == best]
    rec.update({"tier": best, "eps_exp": float(np.median(gb["eps"])),
                "eps_exp_spread": float(gb["eps"].max() - gb["eps"].min()),
                "eps_exp_r25": float(np.median(gb["eps_r25"])), "eps_exp_r75": float(np.median(gb["eps_r75"])),
                "eps_exp_uncorr": float(np.median(gb["eps_uncorr"])),
                "f_median": float(np.median(gb["f"])), "routes": ";".join(sorted(set(gb["route"]))),
                "sources": ";".join(sorted(set(gb["source"]))), "refs": " | ".join(gb["ref"]),
                "pstat": ";".join(sorted(set(gb["pstat"]))), "p_rule": ";".join(sorted(set(gb["p_rule"].astype(str)))),
                "only_RII_R2": bool(set(gb["route"]) == {"R2_RII"}),
                "near_stoich_any": bool((gb["stoich"] == "near_stoichiometric").any()),
                "mean_n_only_all": bool(gb["mean_n_only"].all()),
                "Eg_ref": float(gb["Eg_ref"].iloc[0]), "Eg_ref_source": gb["Eg_ref_source"].iloc[0],
                "in_H5_49": jid in jid49})
    for k in ("eps_O", "eps_M", "Eg_O", "Eg_M", "E_P", "u", "y", "hbar_wp_A", "family", "is_light", "E_form", "icsd"):
        rec[k] = row[k]
    f = row["formula"]
    rec["Eg_V1"] = float(mb.loc[f, "Eg_V1"]) if f in mb.index and mb.loc[f, "Eg_V1"] > 0 else np.nan
    rec["n_matbench_rows"] = int(mb.loc[f, "n_matbench_rows"]) if f in mb.index else 0
    mats.append(rec)
M = pd.DataFrame(mats).sort_values(["tier", "formula"])
M.to_csv(OUT / "crystals_A38.csv", index=False)
flow["crystals_by_tier"] = M["tier"].value_counts().to_dict()
flow["formulas_by_tier"] = M.groupby("tier")["formula"].nunique().to_dict()
flow["S_primary_crystals"] = int(M["tier"].isin(["Q1", "Q2"]).sum())
flow["S_primary_formulas"] = int(M.loc[M["tier"].isin(["Q1", "Q2"]), "formula"].nunique())
flow["S_all_crystals"] = len(M)
flow["H5_49_found_any_tier"] = int(M["in_H5_49"].sum())
flow["H5_49_in_S_primary"] = int((M["in_H5_49"] & M["tier"].isin(["Q1", "Q2"])).sum())
# overlap with the frozen 49: same jid? same formula different jid?
ov = []
for _, r in h5_49.iterrows():
    hit = M[M["jid"] == r["jid"]]
    same_f = M[(M["formula"] == r["formula"]) & (M["jid"] != r["jid"])]
    ov.append({"jid_H5": r["jid"], "formula": r["formula"], "spg_H5": r["spg"], "eps_exp_H5": r["eps_exp"],
               "in_A38": len(hit) > 0, "tier_A38": hit["tier"].iloc[0] if len(hit) else "",
               "eps_exp_A38": hit["eps_exp"].iloc[0] if len(hit) else np.nan,
               "pstat_A38": hit["pstat"].iloc[0] if len(hit) else "",
               "other_jids_same_formula_A38": ";".join(f"{a}(spg {b},{t})" for a, b, t in
                                                       zip(same_f["jid"], same_f["spg"], same_f["tier"]))})
ov = pd.DataFrame(ov)
ov.to_csv(OUT / "overlap_with_H5_49.csv", index=False)
# why the 49 dropped (if any): status of their RII pages under A-38
flow["H5_49_status"] = {"same_jid_in_S_primary": int((ov["in_A38"] & ov["tier_A38"].isin(["Q1", "Q2"])).sum()),
                        "same_jid_Q3": int((ov["tier_A38"] == "Q3").sum()),
                        "not_found_same_jid": int((~ov["in_A38"]).sum()),
                        "eps_identical_where_Q1": int(((ov["tier_A38"] == "Q1") &
                                                       (np.abs(ov["eps_exp_A38"] - ov["eps_exp_H5"]) < 1e-9)).sum())}
flow["calibration"] = calib
json.dump(flow, open(OUT / "match_flow.json", "w"), indent=1, default=str)
print(json.dumps(flow, indent=1, default=str))
