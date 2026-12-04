"""A-37 step 1: reduce the JARVIS raw-files index (figshare file 25295732) to the P_L / placebo candidates
that have BOTH an OPT-LOPTICS and a TBMBJ zip. Writes results/revision/spectra/candidates.csv.
Reads only file metadata (name, url, size, md5) plus the frozen analysis table (no spectra).
Usage: .venv/bin/python -I scripts/spectra/s01_index.py <path to downloaded index zip>
"""
import hashlib
import json
import os
import sys
import zipfile

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "revision", "spectra")
TABLE = os.path.join(ROOT, "results", "raw", "run_20261201T022312Z", "01_build", "analysis_table.csv.gz")


def main(idx_zip):
    sha = hashlib.sha256(open(idx_zip, "rb").read()).hexdigest()
    z = zipfile.ZipFile(idx_zip)
    d = json.loads(z.read(z.namelist()[0]))
    lv = {}
    for key, tag in (("OPT-LOPTICS", "O"), ("TBMBJ", "M")):
        rows = {}
        dup = 0
        for r in d[key]:
            jid = r["name"].replace(".zip", "")
            if jid in rows:
                dup += 1
                continue  # keep first listing; duplicates counted
            rows[jid] = r
        lv[tag] = rows
        print(key, len(d[key]), "duplicates skipped", dup)
    t = pd.read_csv(TABLE)
    keep = t[t["pop__P_L"] | t["pop__P_placebo"]].copy()
    out = []
    for _, r in keep.iterrows():
        o, m = lv["O"].get(r["jid"]), lv["M"].get(r["jid"])
        out.append({"jid": r["jid"], "formula": r["formula"], "family": r["family"], "nat": r["nat"],
                    "pop": "P_L" if r["pop__P_L"] else "placebo", "u": r["u"],
                    "has_both": bool(o and m),
                    "url_O": o["download_url"] if o else "", "size_O": o["size"] if o else -1,
                    "md5_O": o["computed_md5"] if o else "",
                    "url_M": m["download_url"] if m else "", "size_M": m["size"] if m else -1,
                    "md5_M": m["computed_md5"] if m else ""})
    c = pd.DataFrame(out)
    c.to_csv(os.path.join(OUT, "candidates.csv"), index=False)
    meta = {"index_url": "https://ndownloader.figshare.com/files/25295732", "index_zip_sha256": sha,
            "index_json_name": z.namelist()[0], "n_OPT_LOPTICS": len(d["OPT-LOPTICS"]), "n_TBMBJ": len(d["TBMBJ"]),
            "P_L_total": int((c["pop"] == "P_L").sum()), "P_L_both": int(((c["pop"] == "P_L") & c["has_both"]).sum()),
            "placebo_total": int((c["pop"] == "placebo").sum()),
            "placebo_both": int(((c["pop"] == "placebo") & c["has_both"]).sum())}
    json.dump(meta, open(os.path.join(OUT, "candidates_meta.json"), "w"), indent=1)
    print(meta)


if __name__ == "__main__":
    main(sys.argv[1])
