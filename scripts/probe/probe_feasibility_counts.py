"""Feasibility probe (non-confirmatory). Counts units passing each pre-specified inclusion step and the size of the
experimental-validation overlap. It never computes any statistic relating permittivity to band gap; permittivity
values are touched only for the validity check eps > 1 and eps < 100."""
import json, sys, zipfile, re, collections, gzip, os
from fractions import Fraction
from math import gcd
jz, rii_root, mb = sys.argv[1], sys.argv[2], sys.argv[3]
def parse_formula(s):
    s = s.replace(" ", "")
    def parse(i):
        d = collections.Counter()
        while i < len(s):
            c = s[i]
            if c == "(":
                sub, i = parse(i + 1)
                m = re.match(r"[0-9.]+", s[i:]); k = Fraction(m.group()) if m else 1; i += len(m.group()) if m else 0
                for e, v in sub.items(): d[e] += v * k
            elif c == ")":
                return d, i + 1
            else:
                m = re.match(r"([A-Z][a-z]?)([0-9.]*)", s[i:])
                if not m: raise ValueError(s)
                d[m.group(1)] += Fraction(m.group(2)) if m.group(2) else 1; i += len(m.group())
        return d, i
    d, _ = parse(0)
    return d
def reduced(d):
    fr = [Fraction(v).limit_denominator(1000) for v in d.values()]
    den = 1
    for f in fr: den = den * f.denominator // gcd(den, f.denominator)
    ints = [int(f * den) for f in fr]
    g = 0
    for x in ints: g = gcd(g, x)
    return tuple(sorted((e, int(Fraction(v).limit_denominator(1000) * den) // g) for e, v in d.items()))
LIGHT = set("H Li Be B C N O F Na Mg Al Si P S Cl K Ca".split())
FBLOCK = set("Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Th Pa U Np Pu Am Cm".split())
def f(v):
    try: return float(v)
    except: return None
with zipfile.ZipFile(jz) as z: data = json.loads(z.read(z.namelist()[0]))
flow = collections.OrderedDict(); flow["all entries"] = len(data)
keep = []
for d in data:
    go, gm = f(d.get("optb88vdw_bandgap")), f(d.get("mbj_bandgap"))
    eo = [f(d.get(k)) for k in ("epsx","epsy","epsz")]; em = [f(d.get(k)) for k in ("mepsx","mepsy","mepsz")]
    if go is None or gm is None or None in eo or None in em: continue
    keep.append(d)
flow["paired OPT+MBJ gap and eps"] = len(keep)
steps = [
 ("3D crystal (dimensionality in {3D-bulk, intercalated ion})", lambda d: d.get("dimensionality") in ("3D-bulk","intercalated ion")),
 ("non-magnetic |magmom_outcar| < 0.05", lambda d: f(d.get("magmom_outcar")) is not None and abs(f(d.get("magmom_outcar"))) < 0.05),
 ("no f-block elements", lambda d: not (set(d["atoms"]["elements"]) & FBLOCK)),
 ("OPT gap >= 0.1 eV", lambda d: f(d["optb88vdw_bandgap"]) >= 0.1),
 ("MBJ gap - OPT gap >= 0.05 eV", lambda d: f(d["mbj_bandgap"]) - f(d["optb88vdw_bandgap"]) >= 0.05),
 ("1 < all eps < 100 (validity)", lambda d: all(1 < f(d[k]) < 100 for k in ("epsx","epsy","epsz","mepsx","mepsy","mepsz"))),
]
cur = keep
for name, fn in steps:
    cur = [d for d in cur if fn(d)]; flow[name] = len(cur)
elig = cur
flow["sensitivity subset: experimentally known structure (icsd non-empty)"] = sum(1 for d in elig if str(d.get("icsd","")).strip() not in ("","na","None","[]"))
flow["placebo pool size (0 <= MBJ-OPT < 0.05 eV, other filters same)"] = None
flow["light-element subset (all elements in H..Ca, Z<=20, no noble gases)"] = sum(1 for d in elig if set(d["atoms"]["elements"]) <= LIGHT)
forms = collections.Counter(reduced(parse_formula(d["formula"])) for d in elig)
flow["distinct reduced formulas among eligible"] = len(forms)
flow["distinct reduced formulas, light subset"] = len({reduced(parse_formula(d["formula"])) for d in elig if set(d["atoms"]["elements"]) <= LIGHT})
flow["placebo pool: eligible-before-gap-change step with 0<=MBJ-OPT<0.05"] = None
# experimental overlap
cat = open(os.path.join(rii_root, "database/catalog-nk.yml"), encoding="utf-8").read()
main = cat.split("- SHELF: organic")[0]
books = re.findall(r"- BOOK: (\S+)", main)
bulk_books = set()
cur_book, cur_div = None, ""
for line in main.splitlines():
    m = re.match(r"\s+- BOOK: (\S+)", line)
    if m: cur_book = m.group(1); cur_div = ""; continue
    m = re.match(r"\s+- DIVIDER: \"(.*)\"", line)
    if m: cur_div = m.group(1); continue
    m = re.match(r"\s+- PAGE: (\S+)", line)
    if m and cur_book:
        bad = any(t in cur_div.lower() for t in ("film","amorphous","liquid","gas","nanoparticle","2d","flake","model","simulation","monolayer"))
        if not bad: bulk_books.add(cur_book)
def try_red(b):
    try: return reduced(parse_formula(b.split("-")[0]))
    except Exception: return None
rii_forms = {try_red(b) for b in bulk_books} - {None}
mbd = json.load(gzip.open(mb))
mb_forms = {}
for comp, g in mbd["data"]:
    try: mb_forms[reduced(parse_formula(comp))] = g
    except Exception: pass
flow["refractiveindex.info main books"] = len(books)
flow["... with >=1 bulk/thick-film experimental page"] = len(bulk_books)
flow["... parsable formulas"] = len(rii_forms)
ov = set(forms) & rii_forms
flow["overlap eligible JARVIS formulas x refractiveindex.info bulk"] = len(ov)
flow["... and in Matbench expt_gap with gap > 0"] = sum(1 for k in ov if mb_forms.get(k, 0) > 0)
flow["... of which light-element"] = sum(1 for k in ov if mb_forms.get(k, 0) > 0 and set(e for e, _ in k) <= LIGHT)
for k, v in flow.items(): print(f"{k:85s} {v}")
