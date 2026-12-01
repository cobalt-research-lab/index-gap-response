"""Independent second implementation of the central estimates (spec §25).

Written separately from src/pennresp: standard library only (json, zipfile, math, random, csv, tarfile), no numpy,
no pandas, no shared code. Re-derives the populations from the raw JARVIS archive and recomputes the central
numbers, then compares them with the pipeline outputs of a run directory.

Usage: python3 -I scripts/audit/independent_check.py results/raw/run_<UTC> > results/tables/independent_check.csv
"""
import csv
import json
import math
import random
import sys
import zipfile
import tarfile
import os
import re

RUN = sys.argv[1]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# valence table typed independently from MATHEMATICAL_FORMULATION.md Table 1
sp = {"H": 1, "Li": 1, "Be": 2, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Na": 1, "Mg": 2, "Al": 3, "Si": 4, "P": 5,
      "S": 6, "Cl": 7, "K": 1, "Ca": 2, "Rb": 1, "Cs": 1, "Sr": 2, "Ba": 2}
for row, start in ((["Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni"], 3), (["Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd"], 3),
                   (["La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt"], 3)):
    for i, el in enumerate(row):
        sp[el] = start + i
for el in ("Cu", "Ag", "Au"):
    sp[el] = 1
for el in ("Zn", "Cd", "Hg"):
    sp[el] = 2
for row in (["Ga", "Ge", "As", "Se", "Br"], ["In", "Sn", "Sb", "Te", "I"], ["Tl", "Pb", "Bi"]):
    for i, el in enumerate(row):
        sp[el] = 3 + i
dten = set("Cu Zn Ga Ge As Se Br Ag Cd In Sn Sb Te I Au Hg Tl Pb Bi".split())
light = set("H Li Be B C N O F Na Mg Al Si P S Cl K Ca".split())
fblock = set("Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Th Pa U Np Pu Am Cm".split())
noble = set("He Ne Ar Kr Xe Rn".split())
tm = set("Sc Ti V Cr Mn Fe Co Ni Y Zr Nb Mo Tc Ru Rh Pd La Hf Ta W Re Os Ir Pt".split())


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if x == x and abs(x) != float("inf") else None


def det3(m):
    a, b, c = m
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))


def redform(els):
    cnt = {}
    for e in els:
        cnt[e] = cnt.get(e, 0) + 1
    g = 0
    for v in cnt.values():
        g = math.gcd(g, v)
    return "".join(e + ("" if cnt[e] // g == 1 else str(cnt[e] // g)) for e in sorted(cnt))


zp = os.path.join(ROOT, "data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip")
with zipfile.ZipFile(zp) as z:
    recs = json.loads(z.read(z.namelist()[0]))

P_all, P_L, P_F, plc = [], [], [], []
for d in recs:
    go, gm = num(d.get("optb88vdw_bandgap")), num(d.get("mbj_bandgap"))
    eo = [num(d.get(k)) for k in ("epsx", "epsy", "epsz")]
    em = [num(d.get(k)) for k in ("mepsx", "mepsy", "mepsz")]
    if go is None or gm is None or None in eo or None in em:
        continue
    if d.get("dimensionality") not in ("3D-bulk", "intercalated ion"):
        continue
    mm = num(d.get("magmom_outcar"))
    if mm is None or abs(mm) >= 0.05:
        continue
    els = d["atoms"]["elements"]
    es = set(els)
    if es & fblock or es & noble or go < 0.1 or not es <= set(sp):
        continue
    if not all(1 < v < 100 for v in eo + em):
        continue
    dl = gm - go
    vol = abs(det3(d["atoms"]["lattice_mat"]))
    nva = sum(sp[e] for e in els)
    nvb = nva + 10 * sum(1 for e in els if e in dten)
    epo, epm = sum(eo) / 3, sum(em) / 3
    wpa = 37.132766 * math.sqrt(nva / vol)  # A-26 (v1.2): CODATA value; was 37.1324
    wpb = 37.132766 * math.sqrt(nvb / vol)  # A-26
    rec = {"f": redform(els), "go": go, "gm": gm, "dl": dl, "eo": epo, "em": epm, "wpa": wpa,
           "y": math.log((epo - 1) / (epm - 1))}
    if 0 <= dl < 0.05:
        plc.append(rec)
        continue
    if dl < 0.05:
        continue
    rec["epa"] = wpa / math.sqrt(epo - 1)
    rec["u"] = math.log(1 + dl / rec["epa"])
    rec["ub"] = math.log(1 + dl / (wpb / math.sqrt(epo - 1)))
    P_all.append(rec)
    if es <= light:
        P_L.append(rec)
    if (es & dten) and not (es & tm):
        P_F.append(rec)


def slope0(rs, uk="u"):
    return sum(r[uk] * r["y"] for r in rs) / sum(r[uk] ** 2 for r in rs)


def ols(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx, b


def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return sab / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))


res = {}
res["n_P_all"] = len(P_all)
res["n_P_L"] = len(P_L)
res["n_P_F"] = len(P_F)
res["n_P_placebo"] = len(plc)
res["n_formulas_P_L"] = len({r["f"] for r in P_L})
res["p_L"] = slope0(P_L)
res["p_all"] = slope0(P_all)
res["p_FA"] = slope0(P_F)
res["p_FB"] = slope0(P_F, "ub")
dX = [math.log(r["gm"] / r["go"]) for r in P_all]
res["beta_W"] = sum(-r["y"] * x for r, x in zip(P_all, dX)) / sum(x * x for x in dX)
XM = [math.log(r["gm"]) for r in P_all]
YM = [math.log(r["em"] - 1) for r in P_all]
aB, bB = ols(XM, YM)
res["beta_B"] = bB
res["delta"] = res["beta_W"] - bB
sel = [i for i, r in enumerate(P_all) if r["dl"] >= 0.3]
rr = [YM[i] - (aB + bB * XM[i]) for i in sel]
bb = [-P_all[i]["y"] / dX[i] for i in sel]
res["rho_r_b"] = pearson(ranks(rr), ranks(bb))
res["NC3_share_y_pos"] = sum(1 for i in sel if P_all[i]["y"] > 0) / len(sel)
ay = sorted(abs(r["y"]) for r in plc)
m = len(ay)
res["NC2_median_abs_y"] = (ay[m // 2] if m % 2 else (ay[m // 2 - 1] + ay[m // 2]) / 2)
a0, b0 = ols([r["u"] for r in P_L], [r["y"] for r in P_L])
res["S13_P_L_intercept"] = a0
res["S13_P_L_slope"] = b0

# independent bootstrap of H1 (Python's Mersenne Twister, different seed and algorithm from the pipeline)
random.seed(12345)
byf = {}
for r in P_L:
    byf.setdefault(r["f"], []).append(r)
keys = list(byf)
bs = []
for _ in range(4000):
    suy = suu = 0.0
    for _k in range(len(keys)):
        for r in byf[keys[random.randrange(len(keys))]]:
            suy += r["u"] * r["y"]
            suu += r["u"] ** 2
    bs.append(suy / suu)
bs.sort()
res["H1_ci_lo_indep_boot"] = bs[int(0.025 * 4000)]
res["H1_ci_hi_indep_boot"] = bs[int(0.975 * 4000) - 1]

# experimental arm: p_exp from the matches file, and independent WDD re-extraction of formula-type pages
em = list(csv.DictReader(open(os.path.join(RUN, "06_experimental_h5", "experimental_matches.csv"))))
num_ = sum(math.log1p((float(r["Eg_M"]) - float(r["Eg_O"])) / float(r["E_P"])) *
           math.log((float(r["eps_O"]) - 1) / (float(r["eps_exp"]) - 1)) for r in em)
den_ = sum(math.log1p((float(r["Eg_M"]) - float(r["Eg_O"])) / float(r["E_P"])) ** 2 for r in em)
res["p_exp_V2_from_matches"] = num_ / den_
res["n_exp"] = len(em)


def n_formula(t, c, lam):
    c = c + [0.0] * (17 - len(c))
    l2 = lam * lam
    if t == 1:
        return math.sqrt(1 + c[0] + sum(c[i] * l2 / (l2 - c[i + 1] ** 2) for i in range(1, 17, 2) if c[i]))
    if t == 2:
        return math.sqrt(1 + c[0] + sum(c[i] * l2 / (l2 - c[i + 1]) for i in range(1, 17, 2) if c[i]))
    if t == 4:
        s = c[0]
        if c[1]:
            s += c[1] * lam ** c[2] / (l2 - c[3] ** c[4])
        if c[5]:
            s += c[5] * lam ** c[6] / (l2 - c[7] ** c[8])
        s += sum(c[i] * lam ** c[i + 1] for i in range(9, 17, 2) if c[i])
        return math.sqrt(s)
    return None


tf = tarfile.open(os.path.join(ROOT, "data/raw/refractiveindex_info/rii-db-e6d15e364f70de1cad8a96a20f75689f2fba8b21.tar.gz"))
members = {m.name.split("/database/")[-1]: m for m in tf.getmembers() if m.isfile()}
pm = list(csv.DictReader(open(os.path.join(RUN, "06_experimental_h5", "rii_page_matches.csv"))))
scr = {(r["book"], r["page"]): r for r in csv.DictReader(open(os.path.join(RUN, "06_experimental_h5", "rii_pages_screen.csv")))}
checked, maxdiff = 0, 0.0
for r in pm:
    if r.get("extract_status") != "ok":
        continue
    s = scr[(r["book"], r["page"])]
    if s["n_source"] != "formula":
        continue
    txt = tf.extractfile(members["data/" + s["data"]]).read().decode()
    mt = re.search(r"type: formula (\d+)", txt)
    co = re.search(r"coefficients: (.+)", txt)
    if not mt or not co:
        continue
    t = int(mt.group(1))
    c = [float(x) for x in co.group(1).split()]
    elo, ehi = float(r["E_lo"]), float(r["E_hi"])
    E = [elo + (ehi - elo) * i / 19 for i in range(20)]
    vals = [n_formula(t, c, 1.2398419843 / e) for e in E]
    if None in vals:
        continue
    X = [e * e for e in E]
    Yv = [1 / (n * n - 1) for n in vals]
    a, slope = ols(X, Yv)  # 1/(n^2-1) = a + slope*E^2 = a - b E^2
    eps = 1 + 1 / a
    maxdiff = max(maxdiff, abs(eps - float(r["eps_static"])))
    checked += 1
res["wdd_pages_rechecked"] = checked
res["wdd_max_abs_diff_eps"] = maxdiff

# compare with pipeline
h1 = json.load(open(os.path.join(RUN, "04_h1", "h1.json")))
h24 = json.load(open(os.path.join(RUN, "05_h2_h3_h4", "h2_h3_h4.json")))
h5 = json.load(open(os.path.join(RUN, "06_experimental_h5", "h5.json")))
n23 = json.load(open(os.path.join(RUN, "03_nc2_nc3", "nc2_nc3.json")))
pc = json.load(open(os.path.join(RUN, "01_build", "population_counts.json")))
pipe = {"n_P_all": pc["P_all"]["n"], "n_P_L": pc["P_L"]["n"], "n_P_F": pc["P_F"]["n"], "n_P_placebo": pc["P_placebo"]["n"],
        "n_formulas_P_L": pc["P_L"]["n_formulas"], "p_L": h1["p_hat"], "p_all": h5["point"]["p_all"],
        "p_FA": h24["point"]["p_FA"], "p_FB": h24["point"]["p_FB"], "beta_W": h24["point"]["beta_W"],
        "beta_B": h24["point"]["beta_B"], "delta": h24["point"]["delta"], "rho_r_b": h24["point"]["rho_r_b"],
        "NC3_share_y_pos": n23["NC3"]["share_y_pos"], "NC2_median_abs_y": n23["NC2"]["median_abs_y"],
        "S13_P_L_intercept": h1["with_intercept_a"], "S13_P_L_slope": h1["with_intercept_slope"],
        "H1_ci_lo_indep_boot": h1["ci_lo"], "H1_ci_hi_indep_boot": h1["ci_hi"],
        "p_exp_V2_from_matches": h5["point"]["p_exp_V2"], "n_exp": h5["n_exp"],
        "wdd_pages_rechecked": "", "wdd_max_abs_diff_eps": ""}
w = csv.writer(sys.stdout)
w.writerow(["quantity", "independent", "pipeline", "abs_diff", "agree"])
for k, v in res.items():
    pv = pipe.get(k, "")
    if pv == "":
        w.writerow([k, v, "", "", "n/a"])
        continue
    diff = abs(float(v) - float(pv))
    tol = 0.02 if "indep_boot" in k else 1e-9 * max(1, abs(float(pv)))
    w.writerow([k, v, pv, diff, diff <= tol])
