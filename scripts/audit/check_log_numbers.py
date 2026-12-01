"""Check that every decimal number in a markdown file matches (at its printed precision) some value in the result files.
Usage: .venv/bin/python -I scripts/audit/check_log_numbers.py paperorchestra/raw_materials/experimental_log.md"""
import glob, json, os, re, sys
import pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
pool = set()
def add(v):
    try:
        f = float(v)
        if f == f: pool.add(f); pool.add(-f)
    except (TypeError, ValueError): pass
def walk(o):
    if isinstance(o, dict): [walk(v) for v in o.values()]
    elif isinstance(o, (list, tuple)): [walk(v) for v in o]
    else: add(o)
files = glob.glob(os.path.join(ROOT, "results", "**", "*.json"), recursive=True)
for f in files: walk(json.load(open(f)))
for f in glob.glob(os.path.join(ROOT, "results", "tables", "*.csv")) + glob.glob(os.path.join(ROOT, "results", "raw", "*", "*", "*.csv")) + glob.glob(os.path.join(ROOT, "results", "raw", "*", "*.csv")):
    try:
        d = pd.read_csv(f, low_memory=False)
    except Exception: continue
    if len(d) > 5000: continue
    for c in d.columns:
        for v in d[c].values:
            if isinstance(v, str):
                for t in re.findall(r"-?\d+\.\d+", v): add(t)
            else: add(v)
pool = sorted(pool)
import bisect
text = open(sys.argv[1]).read()
text = re.sub(r"`[^`]*`", " ", text)  # skip code/paths
bad = []
for m in re.finditer(r"(?<![\w.])(\d+\.\d+)(?![\w.])", text):
    s = m.group(1); dec = len(s.split(".")[1]); v = float(s); tol = 0.5 * 10 ** (-dec) + 1e-12
    i = bisect.bisect_left(pool, v - tol)
    if not (i < len(pool) and pool[i] <= v + tol):
        bad.append((s, text[max(0, m.start() - 40):m.end() + 10].replace("\n", " ")))
print(f"{len(bad)} unmatched decimals")
for b in bad: print(b)
