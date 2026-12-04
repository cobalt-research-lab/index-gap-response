"""A-37 step 6: render every number of results/revision/spectra/summary.json (plus transfer/disk totals from
manifest.csv) as Markdown tables with source paths, so LOG.md copies numbers instead of retyping them.
Output: results/revision/spectra/LOG_tables.md. Run: .venv/bin/python -I scripts/spectra/s06_log_tables.py
"""
import json
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "revision", "spectra")
SRC = "results/revision/spectra/summary.json"


def fmt(v):
    if isinstance(v, float):
        return f"{v:.4g}" if abs(v) < 1e-3 and v != 0 else f"{v:.3f}"
    return str(v)


def flat(d, pre=""):
    for k, v in d.items():
        key = f"{pre}.{k}" if pre else k
        if isinstance(v, dict) and not {"point", "ci_lo", "ci_hi"} <= set(v):
            yield from flat(v, key)
        else:
            yield key, v


def main():
    s = json.load(open(os.path.join(OUT, "summary.json")))
    lines = [f"# A-37 number table (generated from {SRC} by scripts/spectra/s06_log_tables.py)", ""]
    m = pd.read_csv(os.path.join(OUT, "manifest.csv"))
    arr = os.path.join(OUT, "arrays")
    kept = sum(os.path.getsize(os.path.join(arr, f)) for f in os.listdir(arr))
    lines += ["## Transfer and disk [results/revision/spectra/manifest.csv; arrays/]", "",
              f"- zip downloads logged: {len(m)} rows, status counts {m['status'].value_counts().to_dict()}",
              f"- bytes transferred (zips): {m['bytes'].sum():,}; plus raw-files index 5,998,743; "
              f"total {m['bytes'].sum() + 5998743:,} bytes",
              f"- largest single zip: {m['bytes'].max():,} bytes",
              f"- kept arrays: {len(os.listdir(arr))} files, {kept:,} bytes", ""]
    lines += ["| key | value | 95% CI |", "|---|---|---|"]
    for k, v in flat(s):
        if isinstance(v, dict) and "point" in v:
            extra = {kk: vv for kk, vv in v.items() if kk not in ("point", "ci_lo", "ci_hi")}
            lines.append(f"| {k} | {fmt(v['point'])} | {fmt(v['ci_lo'])} – {fmt(v['ci_hi'])} "
                         f"{json.dumps(extra) if extra else ''} |")
        else:
            lines.append(f"| {k} | {json.dumps(v) if isinstance(v, (dict, list)) else fmt(v)} | |")
    open(os.path.join(OUT, "LOG_tables.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
