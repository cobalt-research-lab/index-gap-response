"""Independent re-implementation of the core numbers of the frozen protocol v1.0 (+ AMENDMENTS A-01..A-24).

Written from the protocol text only (research/MATHEMATICAL_FORMULATION.md, EXPERIMENT_PROTOCOL.md,
STATISTICAL_ANALYSIS_PLAN.md, AMENDMENTS.md). It does NOT import src/ (pennresp) and reads the raw JARVIS-DFT,
refractiveindex.info and Matbench files directly. Bootstrap: own code, 2,000 cluster resamples, a different
generator (MT19937) and a different seed from the pipeline.

Usage (project root):
  .venv/bin/python -I scripts/verify/independent_check.py results/raw/run_<UTC>
Writes results/raw/verify_<UTC>/ (independent_values.csv, comparison.csv, per-entry tables, log).
"""
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tarfile
import time
import zipfile
from fractions import Fraction
from math import gcd

import numpy as np
import pandas as pd
import yaml
from scipy import constants as sc
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(ROOT, "results/raw/run_20261130T220733Z")
TS = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
OUT = os.path.join(ROOT, "results", "raw", f"verify_{TS}")
os.makedirs(OUT)
B = 2000
SEED = 424242  # deliberately different from the pipeline's 20261130
LOG = open(os.path.join(OUT, "log.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


# ---------------------------------------------------------------------------------------------- inputs
F_JARVIS = os.path.join(ROOT, "data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip")
F_RII = os.path.join(ROOT, "data/raw/refractiveindex_info/rii-db-e6d15e364f70de1cad8a96a20f75689f2fba8b21.tar.gz")
F_MB = os.path.join(ROOT, "data/raw/matbench_expt_gap/matbench_expt_gap.json.gz")
SHA = {F_JARVIS: "f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5",
       F_RII: "fcfe11b5e12a7e6a9c82566027c6e4cc2b8011c1c06cf66959f8b4c5154b5c3d",
       F_MB: "783e7d1461eb83b00b2f2942da4b95fda5e58a0d1ae26b581c24cf8a82ca75b2"}
for f, h in SHA.items():
    got = hashlib.sha256(open(f, "rb").read()).hexdigest()
    say("sha256", os.path.basename(f), "OK" if got == h else "MISMATCH")
    if got != h:
        raise SystemExit("checksum mismatch")

# ---------------------------------------------------------------------------------------------- Table 1
# Transcribed from MATHEMATICAL_FORMULATION.md Table 1 (convention A)
TABLE1 = ("H 1; Li 1, Be 2, B 3, C 4, N 5, O 6, F 7; Na 1, Mg 2, Al 3, Si 4, P 5, S 6, Cl 7; K 1, Ca 2; "
          "Sc 3, Ti 4, V 5, Cr 6, Mn 7, Fe 8, Co 9, Ni 10; Y 3, Zr 4, Nb 5, Mo 6, Tc 7, Ru 8, Rh 9, Pd 10; "
          "La 3, Hf 4, Ta 5, W 6, Re 7, Os 8, Ir 9, Pt 10; Cu 1, Ag 1, Au 1; Zn 2, Cd 2, Hg 2; "
          "Ga 3, Ge 4, As 5, Se 6, Br 7, In 3, Sn 4, Sb 5, Te 6, I 7, Tl 3, Pb 4, Bi 5; Rb 1, Cs 1; Sr 2, Ba 2")
VAL_A = {tok.split()[0]: int(tok.split()[1]) for tok in re.split(r"[;,]\s*", TABLE1)}
FILLED = set("Cu Zn Ga Ge As Se Br Ag Cd In Sn Sb Te I Au Hg Tl Pb Bi".split())
VAL_B = {e: v + (10 if e in FILLED else 0) for e, v in VAL_A.items()}
GROUPS_3_10 = set("Sc Ti V Cr Mn Fe Co Ni Y Zr Nb Mo Tc Ru Rh Pd La Hf Ta W Re Os Ir Pt".split())
LIGHTSET = set("H Li Be B C N O F Na Mg Al Si P S Cl K Ca".split())
F_BLOCK = set("Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Th Pa U Np Pu Am Cm".split())
NOBLES = set("He Ne Ar Kr Xe Rn".split())
# groups 1-3 and 12-14 (cation candidates of the anion-family rule)
CAT_GROUPS = set("H Li Na K Rb Cs Be Mg Ca Sr Ba Sc Y La Zn Cd Hg B Al Ga In Tl C Si Ge Sn Pb".split())
# Pauling electronegativities (standard values), anion-family heuristic only
EN = dict(H=2.20, Li=0.98, Be=1.57, B=2.04, C=2.55, N=3.04, O=3.44, F=3.98, Na=0.93, Mg=1.31, Al=1.61, Si=1.90,
          P=2.19, S=2.58, Cl=3.16, K=0.82, Ca=1.00, Sc=1.36, Zn=1.65, Ga=1.81, Ge=2.01, As=2.18, Se=2.55, Br=2.96,
          Rb=0.82, Sr=0.95, Y=1.22, Cd=1.69, In=1.78, Sn=1.96, Sb=2.05, Te=2.10, I=2.66, Cs=0.79, Ba=0.89,
          La=1.10, Hg=2.00, Tl=1.62, Pb=2.33)
ANIONS = {"O": "oxide", "F": "fluoride", "Cl": "other_halide", "Br": "other_halide", "I": "other_halide",
          "S": "chalcogenide", "Se": "chalcogenide", "Te": "chalcogenide",
          "N": "pnictide", "P": "pnictide", "As": "pnictide", "Sb": "pnictide"}

# plasma constant: frozen value and CODATA recomputation (scipy.constants = CODATA 2022)
K_FROZEN = 37.1324
K_CODATA = sc.hbar * math.sqrt(1e30 * sc.e ** 2 / (sc.epsilon_0 * sc.m_e)) / sc.e
say(f"plasma constant: frozen {K_FROZEN}, CODATA {K_CODATA:.6f}, rel. diff {K_CODATA / K_FROZEN - 1:.3e}")


def family(els):
    present_cat = [e for e in els if e in CAT_GROUPS]
    cls = set()
    for a in els:
        if a in ANIONS and any(EN[c] < EN[a] for c in present_cat):
            cls.add(ANIONS[a])
    if len(cls) == 0:
        return "other"
    return "mixed_anion" if len(cls) > 1 else next(iter(cls))


def red_formula(counts):
    g = 0
    for v in counts.values():
        g = gcd(g, int(v))
    return "".join(e + ("" if counts[e] // g == 1 else str(counts[e] // g)) for e in sorted(counts))


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return np.nan
    return x if math.isfinite(x) else np.nan


# ---------------------------------------------------------------------------------------------- JARVIS
t0 = time.time()
with zipfile.ZipFile(F_JARVIS) as z:
    recs = json.loads(z.read(z.namelist()[0]))
N_ALL = len(recs)
rows = []
for r in recs:
    els = r["atoms"]["elements"]
    cnt = {}
    for e in els:
        cnt[e] = cnt.get(e, 0) + 1
    L = np.array(r["atoms"]["lattice_mat"], dtype=float)
    rows.append(dict(
        jid=r["jid"], els=frozenset(cnt), formula=red_formula(cnt), nat=len(els),
        V=abs(np.linalg.det(L)), NA=sum(VAL_A.get(e, np.nan) for e in els),
        NB=sum(VAL_B.get(e, np.nan) for e in els),
        EgO=num(r.get("optb88vdw_bandgap")), EgM=num(r.get("mbj_bandgap")),
        ex=num(r.get("epsx")), ey=num(r.get("epsy")), ez=num(r.get("epsz")),
        mx=num(r.get("mepsx")), my=num(r.get("mepsy")), mz=num(r.get("mepsz")),
        dim=r.get("dimensionality"), mag=num(r.get("magmom_outcar")), spg=num(r.get("spg_number")),
        Ef=num(r.get("formation_energy_peratom")),
        icsd=str(r.get("icsd", "")).strip() not in ("", "na", "None", "[]", "nan"),
        dfpt=num(r.get("dfpt_piezo_max_dielectric_electronic"))))
del recs
T = pd.DataFrame(rows)
say(f"JARVIS parsed: {N_ALL} entries in {time.time() - t0:.0f}s")
EPS6 = ["ex", "ey", "ez", "mx", "my", "mz"]
T["I1"] = T[["EgO", "EgM"] + EPS6].notna().all(axis=1)
T["I2"] = T["dim"].isin(["3D-bulk", "intercalated ion"])
T["I3"] = T["mag"].abs() < 0.05
T["I4"] = T["els"].map(lambda s: not (s & F_BLOCK) and not (s & NOBLES))
T["I5"] = T["EgO"] >= 0.1
T["Delta"] = T["EgM"] - T["EgO"]
T["I6"] = T["Delta"] >= 0.05
T["I7"] = ((T[EPS6] > 1) & (T[EPS6] < 100)).all(axis=1)
T["I8"] = T["els"].map(lambda s: s <= set(VAL_A))

flow = [("all entries", N_ALL)]
m = pd.Series(True, index=T.index)
for k in ["I1", "I2", "I3", "I4", "I5", "I6", "I7", "I8"]:
    if k == "I6":
        n_neg = int((m & (T["Delta"] < 0)).sum())
        n_plc = int((m & (T["Delta"] >= 0) & (T["Delta"] < 0.05)).sum())
    m = m & T[k]
    flow.append((k, int(m.sum())))
say("inclusion flow:", flow, "| Delta<0 at I6:", n_neg, "| 0<=Delta<0.05 at I6:", n_plc)

T["epsO"] = T[["ex", "ey", "ez"]].mean(axis=1)
T["epsM"] = T[["mx", "my", "mz"]].mean(axis=1)


def derive(df, K):
    d = df.copy()
    d["wpA"] = K * np.sqrt(d["NA"] / d["V"])
    d["wpB"] = K * np.sqrt(d["NB"] / d["V"])
    d["EP"] = d["wpA"] / np.sqrt(d["epsO"] - 1)
    d["EPB"] = d["wpB"] / np.sqrt(d["epsO"] - 1)
    d["u"] = np.log(1 + d["Delta"] / d["EP"])
    d["uB"] = np.log(1 + d["Delta"] / d["EPB"])
    d["y"] = np.log((d["epsO"] - 1) / (d["epsM"] - 1))
    d["YM"] = np.log(d["epsM"] - 1)
    d["XM"] = np.log(d["EgM"])
    d["dX"] = np.log(d["EgM"] / d["EgO"])
    return d


base_ok = T["I1"] & T["I2"] & T["I3"] & T["I4"] & T["I5"] & T["I8"]
in_all = base_ok & T["I6"] & T["I7"]
in_plc = base_ok & T["I7"] & (T["Delta"] >= 0) & (T["Delta"] < 0.05)  # A-03: I7 also applied
# Primary: the constant as DEFINED in MATHEMATICAL_FORMULATION §1 (hbar*sqrt(n e^2/(eps0 m_e)), CODATA). Variant
# "_frozen_constant": the literal number 37.1324 printed in the frozen text (used by pipeline runs before v1.2).
PA = derive(T[in_all].reset_index(drop=True), K_CODATA)
PAc = derive(T[in_all].reset_index(drop=True), K_FROZEN)
PLC = derive(T[in_plc].reset_index(drop=True), K_CODATA)
for d in (PA, PAc):
    d["L"] = d["els"].map(lambda s: s <= LIGHTSET)
    d["F"] = d["els"].map(lambda s: bool(s & FILLED) and not (s & GROUPS_3_10))
    d["TM"] = d["els"].map(lambda s: bool(s & GROUPS_3_10))
PA["family"] = PA["els"].map(family)
PLC["family"] = PLC["els"].map(family)
PA.drop(columns=["els"]).to_csv(os.path.join(OUT, "independent_P_all.csv.gz"), index=False, compression="gzip")
PLC.drop(columns=["els"]).to_csv(os.path.join(OUT, "independent_placebo.csv"), index=False)

# ---------------------------------------------------------------------------------------------- estimators


def p0(u, y):
    return float(np.dot(u, y) / np.dot(u, u))


def ols(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xm, ym = x.mean(), y.mean()
    b = float(np.sum((x - xm) * (y - ym)) / np.sum((x - xm) ** 2))
    return float(ym - b * xm), b


def spear(a, b):
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def h2h3h4(d):
    bw = float(np.sum(-d["y"].values * d["dX"].values) / np.sum(d["dX"].values ** 2))
    a, bb = ols(d["XM"].values, d["YM"].values)
    s = d[d["Delta"] >= 0.3]
    r = s["YM"].values - a - bb * s["XM"].values
    bel = -s["y"].values / s["dX"].values
    L, Fd = d[d["L"]], d[d["F"]]
    pL, pFA, pFB = p0(L["u"].values, L["y"].values), p0(Fd["u"].values, Fd["y"].values), p0(Fd["uB"].values,
                                                                                            Fd["y"].values)
    return dict(beta_W=bw, beta_B=bb, alpha_B=a, delta=bw - bb, rho_r_b=spear(r, bel),
                rho_r_lnwp=spear(r, np.log(s["wpA"].values)), p_L_joint=pL, p_FA=pFA, p_FB=pFB,
                d_L_minus_FA=pL - pFA, d_FB_minus_L=pFB - pL, n_H3=len(s))


class Clusters:
    def __init__(self, labels):
        self.u, inv = np.unique(np.asarray(labels), return_inverse=True)
        self.groups = [np.flatnonzero(inv == g) for g in range(len(self.u))]
        self.G = len(self.u)

    def draw(self, rng):
        pick = rng.integers(0, self.G, size=self.G)
        return np.concatenate([self.groups[g] for g in pick]), pick


rng_master = np.random.Generator(np.random.MT19937(SEED))


def mc_se_quantile(draws, q, reps=300, rng=None):
    """Monte Carlo SE of an empirical quantile of `draws` (resampling the bootstrap draws themselves)."""
    draws = np.asarray(draws)
    draws = draws[np.isfinite(draws)]
    qs = [np.quantile(draws[rng.integers(0, len(draws), len(draws))], q) for _ in range(reps)]
    return float(np.std(qs, ddof=1))


results = {}  # name -> dict(point, draws)


def record(name, point, draws=None, n=None):
    results[name] = {"point": point, "draws": None if draws is None else np.asarray(draws, float), "n": n}


# ---- counts
pops = {"P_all": PA, "P_L": PA[PA["L"]], "P_F": PA[PA["F"]], "P_TM": PA[PA["TM"]], "P_placebo": PLC}
for k, d in pops.items():
    record(f"n_{k}", len(d))
    record(f"n_formulas_{k}", d["formula"].nunique())
for k, v in flow:
    record(f"flow_{k}", v)
record("flow_Delta_negative_at_I6", n_neg)
record("flow_placebo_pool_at_I6", n_plc)

# ---- H1 (P_L)
dL = PA[PA["L"]]
uL, yL = dL["u"].values, dL["y"].values
clL = Clusters(dL["formula"].values)
rng = np.random.Generator(np.random.MT19937([SEED, 1]))
bt = []
for _ in range(B):
    idx, _ = clL.draw(rng)
    bt.append([p0(uL[idx], yL[idx]), *ols(uL[idx], yL[idx])])
bt = np.array(bt)
record("H1_p_eff_L", p0(uL, yL), bt[:, 0], len(dL))
a_, b_ = ols(uL, yL)
record("H1_with_intercept_a", a_, bt[:, 1], len(dL))
record("H1_with_intercept_slope", b_, bt[:, 2], len(dL))
dLc = PAc[PAc["L"]]
record("H1_p_eff_L_frozen_constant", p0(dLc["u"].values, dLc["y"].values))

# ---- H2-H4 joint (P_all), A-05/A-12
pt = h2h3h4(PA)
clA = Clusters(PA["formula"].values)
rng = np.random.Generator(np.random.MT19937([SEED, 2]))
keys = [k for k in pt if k != "n_H3"]
bt = np.full((B, len(keys)), np.nan)
for i in range(B):
    idx, _ = clA.draw(rng)
    s = h2h3h4(PA.iloc[idx])
    bt[i] = [s[k] for k in keys]
for j, k in enumerate(keys):
    record(k, pt[k], bt[:, j], len(PA))
results["delta"]["ci90"] = tuple(np.quantile(bt[:, keys.index("delta")], [0.05, 0.95]))
record("n_H3", pt["n_H3"])
ptc = h2h3h4(PAc)
for k in ("delta", "rho_r_b", "d_L_minus_FA", "d_FB_minus_L"):
    record(k + "_frozen_constant", ptc[k])
fam_counts = PA["family"].value_counts().to_dict()
say("P_all family counts (independent):", fam_counts)

# ---- placebo NC2
ay = np.abs(PLC["y"].values)
clP = Clusters(PLC["formula"].values)
rng = np.random.Generator(np.random.MT19937([SEED, 3]))
bt = [np.median(ay[clP.draw(rng)[0]]) for _ in range(B)]
record("NC2_placebo_median_abs_y", float(np.median(ay)), bt, len(PLC))
record("NC2_placebo_median_y", float(np.median(PLC["y"].values)))

# ---------------------------------------------------------------------------------------------- refractiveindex.info
t0 = time.time()
tf = tarfile.open(F_RII, "r:gz")
members = {}
for mbr in tf.getmembers():
    if mbr.isfile() and "/database/" in mbr.name:
        members[mbr.name.split("/database/", 1)[1]] = mbr


def rd(rel):
    mbr = members.get(rel)
    return None if mbr is None else tf.extractfile(mbr).read().decode("utf-8")


catalog = yaml.safe_load(rd("catalog-nk.yml"))
main = next(c for c in catalog if c.get("SHELF") == "main")
HC = sc.h * sc.c / sc.e * 1e6  # eV*um
BAD_DIV = ["film", "amorphous", "liquid", "gas", "nanoparticle", "2d", "flake", "model", "simulation", "monolayer"]
BAD_DIV_V11 = ["ab initio", "calculation"]  # A-19
BAD_PAGE = ["film", "amorphous", "nanoparticle", "thin", "liquid", "melt", "doped", "alloy", "%"]
KW = [("rutile", {136}), ("anatase", {141}), ("brookite", {61}), ("wurtzite", {186}), ("zinc blende", {216}),
      ("zincblende", {216}), ("sphalerite", {216}), ("diamond", {227}), ("rocksalt", {225}), ("rock-salt", {225}),
      ("fluorite", {225}), ("corundum", {167}), ("sapphire", {167}), ("α-quartz", {152, 154}),
      ("quartz", {152, 154}), ("calcite", {167}), ("aragonite", {62}), ("spinel", {227}), ("perovskite", None),
      ("6h-sic", {186}), ("4h-sic", {186}), ("3c-sic", {216})]
SUFFIX = {"o": ("uni", "o"), "e": ("uni", "e"), "alpha": ("bi", "1"), "beta": ("bi", "2"), "gamma": ("bi", "3"),
          "x": ("bi", "1"), "y": ("bi", "2"), "z": ("bi", "3"), "α": ("bi", "1"), "β": ("bi", "2"), "γ": ("bi", "3")}
# The protocol text lists -alpha/-beta/-gamma/-x/-y/-z only. The catalogue also uses Greek letters (-α/-β/-γ).
# Both readings are run: GREEK=False is the literal text; GREEK=True treats -α/-β/-γ as biaxial components.
TEMP = re.compile(r"(-?\d+(?:\.\d+)?)\s*(°\s?C|ºC|deg\s?C|K)(?![A-Za-z])")


def parse_book(book):
    if not re.fullmatch(r"(?:[A-Z][a-z]?(?:\d+(?:\.\d+)?)?)+", book):
        return None
    cnt = {}
    for el, k in re.findall(r"([A-Z][a-z]?)(\d+(?:\.\d+)?)?", book):
        cnt[el] = cnt.get(el, Fraction(0)) + (Fraction(k) if k else Fraction(1))
    den = 1
    for v in cnt.values():
        den = den * v.denominator // gcd(den, v.denominator)
    return red_formula({e: int(v * den) for e, v in cnt.items()})


def temps_K(comments, cond):
    out = []
    for mm in TEMP.finditer(comments):
        v = float(mm.group(1))
        out.append(v if mm.group(2) == "K" else v + 273.15)
    if isinstance(cond, dict) and "temperature" in cond:
        try:
            out.append(float(cond["temperature"]))
        except (TypeError, ValueError):
            pass
    return out


def n_of_formula(ft, c, lam):
    c = list(c) + [0.0] * 20
    L2 = lam * lam
    if ft == 1:
        n2 = 1 + c[0] + sum(c[i] * L2 / (L2 - c[i + 1] ** 2) for i in range(1, 17, 2))
        return np.sqrt(n2)
    if ft == 2:
        n2 = 1 + c[0] + sum(c[i] * L2 / (L2 - c[i + 1]) for i in range(1, 17, 2))
        return np.sqrt(n2)
    if ft == 3:
        return np.sqrt(c[0] + sum(c[i] * lam ** c[i + 1] for i in range(1, 17, 2)))
    if ft == 4:
        n2 = c[0] + c[1] * lam ** c[2] / (L2 - c[3] ** c[4]) + c[5] * lam ** c[6] / (L2 - c[7] ** c[8])
        n2 = n2 + sum(c[i] * lam ** c[i + 1] for i in range(9, 17, 2))
        return np.sqrt(n2)
    if ft == 5:
        return c[0] + sum(c[i] * lam ** c[i + 1] for i in range(1, 11, 2))
    if ft == 7:
        Lh = 1 / (L2 - 0.028)
        return c[0] + c[1] * Lh + c[2] * Lh ** 2 + c[3] * L2 + c[4] * L2 ** 2 + c[5] * L2 ** 3
    if ft == 8:
        q = c[0] + c[1] * L2 / (L2 - c[2]) + c[3] * L2
        return np.sqrt((1 + 2 * q) / (1 - q))
    if ft == 9:
        return np.sqrt(c[0] + c[1] / (L2 - c[2]) + c[3] * (lam - c[4]) / ((lam - c[4]) ** 2 + c[5]))
    raise ValueError(ft)


def n_source(doc):
    for blk in doc.get("DATA") or []:
        t = str(blk.get("type", ""))
        if t.startswith("formula "):
            co = [float(x) for x in str(blk["coefficients"]).split()]
            rg = [float(x) for x in str(blk.get("wavelength_range", blk.get("range"))).split()]
            return ("formula", int(t.split()[1]), co, rg)
        if t in ("tabulated n", "tabulated nk"):
            arr = np.array([[float(v) for v in ln.split()] for ln in str(blk["data"]).splitlines() if ln.strip()])
            return ("table", arr[:, 0], arr[:, 1])
    return None


def wdd(src, Eref, e_floor=0.5):
    if src is None:
        return "no_n", np.nan, {}
    if src[0] == "formula":
        if src[1] == 6:
            return "gas_formula", np.nan, {}
        pmin, pmax = HC / src[3][1], HC / src[3][0]
    else:
        pmin, pmax = HC / src[1].max(), HC / src[1].min()
    lo, hi = max(e_floor, pmin), min(0.6 * Eref, 3.1, pmax)
    if hi - lo < 0.4:
        return "window", np.nan, {}
    E = np.linspace(lo, hi, 20)
    if src[0] == "formula":
        with np.errstate(all="ignore"):
            n = n_of_formula(src[1], src[2], HC / E)
    else:
        Et = HC / src[1]
        if np.sum((Et >= lo - 1e-12) & (Et <= hi + 1e-12)) < 5:
            return "lt5", np.nan, {}
        o = np.argsort(Et)
        n = np.interp(E, Et[o], src[2][o])
    if not np.all(np.isfinite(n)) or np.any(n <= 1):
        return "invalid_n", np.nan, {}
    z = 1 / (n ** 2 - 1)
    A = np.vstack([np.ones_like(E), -E ** 2]).T
    (a, b), *_ = np.linalg.lstsq(A, z, rcond=None)
    r2 = 1 - np.sum((z - A @ np.array([a, b])) ** 2) / np.sum((z - z.mean()) ** 2)
    info = {"a": a, "b": b, "r2": r2, "E_lo": lo, "E_hi": hi}
    if b <= 0:
        return "b_le_0", np.nan, info
    if r2 < 0.98:
        return "r2", np.nan, info
    if a <= 0:
        return "a_le_0", np.nan, info
    return "ok", 1 + 1 / a, info


def split_aniso(pid, v11=True, greek=True):
    sfx = "o|e|alpha|beta|gamma|x|y|z" + ("|α|β|γ" if greek else "")
    mm = re.fullmatch(rf"(.*)-({sfx})", pid)
    if mm:
        return mm.group(1), SUFFIX[mm.group(2)]
    if v11:  # A-20: suffix followed by one condition tag
        mm = re.fullmatch(rf"(.*)-({sfx})(-[0-9.]+[CK])", pid)
        if mm:
            return mm.group(1) + mm.group(3), SUFFIX[mm.group(2)]
    return pid, ("iso", None)


def experimental_arm(PA, v11=True, e_floor=0.5, greek=True):
    byf = {f: g for f, g in PA.groupby("formula")}
    pages, stat = [], {}
    for book in main["content"]:
        if "BOOK" not in book:
            continue
        bid, bname = str(book["BOOK"]), str(book.get("name", ""))
        div = ""
        for it in book.get("content", []):
            if "DIVIDER" in it:
                div = str(it["DIVIDER"])
                continue
            if "PAGE" not in it:
                continue
            pid, pname, dpath = str(it["PAGE"]), str(it.get("name", "")), str(it.get("data", ""))
            txt = rd("data/" + dpath)
            doc = yaml.safe_load(txt) if txt else {}
            doc = doc or {}
            com = str(doc.get("COMMENTS") or "")
            pages.append(dict(book=bid, bname=bname, div=div, pid=pid, pname=pname, data=dpath, doc=doc, com=com))
    say("main-shelf pages:", len(pages))
    recs = []
    for p in pages:
        dl = p["div"].lower()
        why = None
        if any(w in dl for w in BAD_DIV):
            why = "divider"
        elif any(w in (p["pid"] + " " + p["pname"]).lower() or w in p["com"].lower() for w in BAD_PAGE):
            why = "page_text"
        else:
            tk = temps_K(p["com"], p["doc"].get("CONDITIONS"))
            if tk and not all(283 <= t <= 303 for t in tk):
                why = "temperature"
            elif p["book"] == "C" and "diamond" not in (p["div"] + " " + p["pname"]).lower():
                why = "carbon_not_diamond"
            elif parse_book(p["book"]) is None:
                why = "book_not_formula"
            elif v11:
                parts = p["data"].split("/")
                if not (len(parts) > 2 and parts[0] == "main" and parse_book(parts[1]) == parse_book(p["book"])):
                    why = "v11_data_path_mismatch"
                elif any(w in dl for w in BAD_DIV_V11):
                    why = "v11_computed_divider"
        rec = dict(book=p["book"], page=p["pid"], status=why or "eligible")
        if why is None:
            f = parse_book(p["book"])
            rec["formula"] = f
            cands = byf.get(f)
            text = " ".join([p["bname"], p["pid"], p["pname"], p["div"], p["com"]]).lower()
            cons = [s for kw, s in KW if kw in text and s is not None]
            allowed = set.intersection(*cons) if cons else None
            if cands is None:
                rec["status"] = "formula_not_in_P_all"
            elif cons and not allowed:
                rec["status"] = "keyword_conflict"
            else:
                if allowed is not None:
                    cands = cands[cands["spg"].isin(allowed)]
                if len(cands) == 0:
                    rec["status"] = "keyword_spg_absent"
                else:
                    best = cands.sort_values("Ef", kind="mergesort").iloc[0]
                    rec["jid"] = best["jid"]
                    st, eps, info = wdd(n_source(p["doc"]), float(best["EgM"]), e_floor)
                    rec.update(status="matched", extract=st, eps=eps, **info)
                    rec["base"], (rec["kind"], rec["comp"]) = split_aniso(p["pid"], v11, greek)
        recs.append(rec)
    R = pd.DataFrame(recs)
    units = []
    M = R[R["status"] == "matched"]
    for (book, base, jid), g in M.groupby(["book", "base", "jid"]):
        iso = g[g["kind"] == "iso"]
        for _, r in iso.iterrows():
            units.append(dict(jid=jid, unit=book + "/" + r["page"], eps=r["eps"] if r["extract"] == "ok" else np.nan))
        an = g[g["kind"] != "iso"]
        if len(an) == 0:
            continue
        kind = "uni" if set(an["kind"]) == {"uni"} else "bi"
        need = {"o", "e"} if kind == "uni" else {"1", "2", "3"}
        comps = {r["comp"]: r for _, r in an.iterrows()}
        if set(comps) != need or not all(comps[c]["extract"] == "ok" for c in need):
            units.append(dict(jid=jid, unit=book + "/" + base + " (aniso)", eps=np.nan))
            continue
        e = (2 * comps["o"]["eps"] + comps["e"]["eps"]) / 3 if kind == "uni" else np.mean([comps[c]["eps"] for c in need])
        units.append(dict(jid=jid, unit=book + "/" + base + " (aniso)", eps=e))
    U = pd.DataFrame(units)
    good = U[np.isfinite(U["eps"])]
    mats = good.groupby("jid").agg(eps_exp=("eps", "median"), n_units=("eps", "size")).reset_index()
    return R, U, mats


mb = json.load(gzip.open(F_MB))


def comp_counts(s):
    """Stack-based composition parser with parentheses and decimal subscripts."""
    stack = [{}]
    for tok in re.findall(r"[A-Z][a-z]?\d*\.?\d*|\(|\)\d*\.?\d*", s.replace(" ", "")):
        if tok == "(":
            stack.append({})
        elif tok.startswith(")"):
            k = Fraction(tok[1:]) if tok[1:] else Fraction(1)
            top = stack.pop()
            for e, v in top.items():
                stack[-1][e] = stack[-1].get(e, Fraction(0)) + v * k
        else:
            mm = re.fullmatch(r"([A-Z][a-z]?)(\d*\.?\d*)", tok)
            k = Fraction(mm.group(2)) if mm.group(2) else Fraction(1)
            stack[-1][mm.group(1)] = stack[-1].get(mm.group(1), Fraction(0)) + k
    if len(stack) != 1 or "".join(re.findall(r"[A-Z][a-z]?\d*\.?\d*|\(|\)\d*\.?\d*", s.replace(" ", ""))) != \
            s.replace(" ", ""):
        raise ValueError(s)
    return stack[0]


mbr = []
for comp, g in mb["data"]:
    try:
        cnt = comp_counts(comp)
        den = 1
        for v in cnt.values():
            den = den * v.denominator // gcd(den, v.denominator)
        mbr.append((red_formula({e: int(v * den) for e, v in cnt.items()}), float(g)))
    except Exception:
        pass
MB = pd.DataFrame(mbr, columns=["formula", "gap"]).groupby("formula")["gap"].median()


def h5_stats(d_all, e):
    out = {"p_all": p0(d_all["u"].values, d_all["y"].values)}
    out["p_exp_V2"] = p0(e["u"].values, e["y_exp"].values) if len(e) >= 3 else np.nan
    v1 = e[np.isfinite(e["u_V1"])]
    out["p_exp_V1"] = p0(v1["u_V1"].values, v1["y_exp"].values) if len(v1) >= 3 else np.nan
    out["p_eff_MBJ_on_Pexp"] = p0(e["u"].values, e["y"].values) if len(e) >= 3 else np.nan
    out["diff_V2"] = out["p_all"] - out["p_exp_V2"]
    out["diff_V1"] = out["p_all"] - out["p_exp_V1"]
    L = d_all[d_all["L"]]
    out["ratio_pL_over_pexpV2_pL_resampled"] = p0(L["u"].values, L["y"].values) / out["p_exp_V2"]
    return out


def run_h5(greek, tag):
    R, U, mats = experimental_arm(PA, greek=greek)
    say(f"[{tag}] page status:", R["status"].value_counts().to_dict())
    say(f"[{tag}] extraction status:", R["extract"].value_counts().to_dict())
    E = mats.merge(PA[["jid", "formula", "epsO", "epsM", "EgO", "EgM", "EP", "u", "y"]], on="jid")
    E["Eg_V1"] = E["formula"].map(MB)
    E.loc[~(E["Eg_V1"] > 0), "Eg_V1"] = np.nan
    E["y_exp"] = np.log((E["epsO"] - 1) / (E["eps_exp"] - 1))
    E["u_V1"] = np.log(1 + (E["Eg_V1"] - E["EgO"]) / E["EP"])
    R.to_csv(os.path.join(OUT, f"independent_rii_pages{tag}.csv"), index=False)
    E.to_csv(os.path.join(OUT, f"independent_experimental_matches{tag}.csv"), index=False)
    record("n_P_exp" + tag, len(E))
    record("n_formulas_P_exp" + tag, E["formula"].nunique())
    pt5 = h5_stats(PA, E)
    eby = {f: g for f, g in E.groupby("formula")}
    rng = np.random.Generator(np.random.MT19937([SEED, 4]))
    k5 = list(pt5)
    bt = np.full((B, len(k5)), np.nan)
    for i in range(B):
        idx, pick = clA.draw(rng)
        parts = [eby[f] for f in clA.u[pick] if f in eby]
        ee = pd.concat(parts) if parts else E.iloc[:0]
        s = h5_stats(PA.iloc[idx], ee)
        bt[i] = [s[k] for k in k5]
    for j, k in enumerate(k5):
        record("H5_" + k + tag, pt5[k], bt[:, j], len(E))
    record("n_V1" + tag, int(np.isfinite(E["u_V1"]).sum()))


t0 = time.time()
run_h5(True, "")
run_h5(False, "_literal_suffixes")
say(f"experimental arm done in {time.time() - t0:.0f}s")

# ---------------------------------------------------------------------------------------------- output
rngq = np.random.Generator(np.random.MT19937([SEED, 9]))
rows = []
for k, v in results.items():
    r = {"quantity": k, "independent": v["point"], "n": v["n"]}
    if v["draws"] is not None:
        d = v["draws"][np.isfinite(v["draws"])]
        r["ci_lo"], r["ci_hi"] = np.quantile(d, [0.025, 0.975])
        r["mcse_lo_B2000"] = mc_se_quantile(d, 0.025, rng=rngq)
        r["mcse_hi_B2000"] = mc_se_quantile(d, 0.975, rng=rngq)
        r["boot_sd"] = float(np.std(d, ddof=1))
    if "ci90" in v:
        r["ci90_lo"], r["ci90_hi"] = v["ci90"]
    rows.append(r)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "independent_values.csv"), index=False)
json.dump({"plasma_constant_frozen": K_FROZEN, "plasma_constant_CODATA2022": K_CODATA, "B": B, "seed": SEED,
           "generator": "MT19937", "family_counts_P_all": fam_counts, "run_compared": RUN},
          open(os.path.join(OUT, "meta.json"), "w"), indent=1)
say("wrote", OUT)
