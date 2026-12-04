"""A-37 step 3: resumable stream-download + parse of the sampled OPT-LOPTICS / TBMBJ zips (plan §1).

For each sample entry and level: download the zip into its own empty scratch directory, check MD5 against the
figshare index, stream vasprun.xml out of the zip (never extracted), keep compact float32 arrays, delete the zip.
Entries with an existing arrays/<jid>.npz are skipped (resumable). Also the re-fetch script for the kept arrays.
Usage: .venv/bin/python -I scripts/spectra/s03_fetch.py <scratch_dir> [max_entries]
"""
import csv
import hashlib
import io
import os
import re
import shutil
import sys
import time
import urllib.request
import zipfile
from datetime import datetime, timezone

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import progress  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "revision", "spectra")
ARR = os.path.join(OUT, "arrays")
MAN = os.path.join(OUT, "manifest.csv")
INDEX_BYTES = 5998743          # raw-files index zip, downloaded once in s01
HARD_CAP = 920_000_000         # plan §1: cumulative transfer cap (bytes)
MAN_COLS = ["jid", "level", "url", "md5_expected", "md5_computed", "bytes", "sha256", "utc", "status", "member",
            "n_vasprun"]

RE_I = re.compile(r'<i(?: type="\w+")? name="(\w+)">\s*([^<]*?)\s*</i>')
RE_R = re.compile(r"<r>(.*?)</r>")


def parse_vasprun(fh):
    """Stream a vasprun.xml (binary file object). Returns dict of arrays and scalars."""
    params, blocks, vol = {}, [], None
    cur, mode, comment = None, None, None
    for raw in io.TextIOWrapper(fh, encoding="utf-8", errors="replace"):
        line = raw.strip()
        if cur is None:
            if line.startswith("<dielectricfunction"):
                m = re.search(r'comment="([^"]*)"', line)
                comment = m.group(1) if m else ""
                cur = {"comment": comment, "imag": [], "real": []}
                continue
            m = RE_I.match(line)
            if m:
                k, v = m.group(1), m.group(2)
                if k in ("NELECT", "NBANDS", "CSHIFT", "NEDOS", "LRPA", "ISYM"):
                    params.setdefault(k, v)
                elif k == "volume":
                    vol = float(v)
            continue
        if line.startswith("</dielectricfunction"):
            blocks.append(cur)
            cur = None
            continue
        if line.startswith("<imag"):
            mode = "imag"
        elif line.startswith("<real"):
            mode = "real"
        elif line.startswith("<r>"):
            cur[mode].append([float(x) for x in RE_R.match(line).group(1).split()])
    if not blocks:
        raise ValueError("no dielectricfunction block")
    dd = [b for b in blocks if b["comment"] == "density-density"]
    b = dd[0] if dd else blocks[0]
    im, re_ = np.array(b["imag"]), np.array(b["real"])
    if im.shape != re_.shape or im.shape[1] < 4:
        raise ValueError(f"bad block shape {im.shape} {re_.shape}")
    return {"E": im[:, 0], "e2": im[:, 1:4].mean(1), "e1": re_[:, 1:4].mean(1), "e1_first": re_[0, 1:4],
            "E_re": re_[:, 0], "nblocks": len(blocks), "block": b["comment"],
            "NELECT": float(params.get("NELECT", "nan")), "NBANDS": float(params.get("NBANDS", "nan")),
            "CSHIFT": float(params.get("CSHIFT", "nan")), "volume": vol if vol is not None else np.nan}


def fetch(url, dest):
    req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)
    return os.path.getsize(dest)


def transferred():
    if not os.path.exists(MAN):
        return INDEX_BYTES
    with open(MAN) as f:
        return INDEX_BYTES + sum(int(r["bytes"] or 0) for r in csv.DictReader(f))


def log_row(row):
    new = not os.path.exists(MAN)
    with open(MAN, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MAN_COLS)
        if new:
            w.writeheader()
        w.writerow(row)


def get_level(jid, level, url, md5, scratch):
    d = os.path.join(scratch, f"{jid}_{level}")
    out = None
    for attempt in range(3):
        if transferred() >= HARD_CAP:
            raise RuntimeError("hard transfer cap reached")
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        zpath = os.path.join(d, "dl.zip")
        row = {"jid": jid, "level": level, "url": url, "md5_expected": md5, "md5_computed": "", "bytes": 0,
               "sha256": "", "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "status": "",
               "member": "", "n_vasprun": 0}
        try:
            time.sleep(1.0)
            row["bytes"] = fetch(url, zpath)
            data = open(zpath, "rb").read()
            row["md5_computed"] = hashlib.md5(data).hexdigest()
            row["sha256"] = hashlib.sha256(data).hexdigest()
            del data
            if row["md5_computed"] != md5:
                row["status"] = f"md5_mismatch_attempt{attempt}"
                log_row(row)
                continue
            with zipfile.ZipFile(zpath) as z:
                mem = [n for n in z.namelist() if n.endswith("vasprun.xml")]
                row["n_vasprun"] = len(mem)
                if not mem:
                    raise ValueError("no vasprun.xml in zip")
                mem.sort(key=lambda n: -z.getinfo(n).file_size)  # largest if several (logged)
                row["member"] = mem[0]
                with z.open(mem[0]) as fh:
                    out = parse_vasprun(fh)
            row["status"] = "ok"
            log_row(row)
            break
        except RuntimeError:
            raise
        except Exception as e:  # network or parse error: log and retry
            row["status"] = f"error_attempt{attempt}: {type(e).__name__}: {str(e)[:80]}"
            log_row(row)
            out = None
            if isinstance(e, ValueError):
                break  # parse errors are not transient
        finally:
            shutil.rmtree(d, ignore_errors=True)
    return out


def main(scratch, max_entries=None):
    os.makedirs(ARR, exist_ok=True)
    os.makedirs(scratch, exist_ok=True)
    with open(os.path.join(OUT, "sample.csv")) as f:
        sample = list(csv.DictReader(f))
    done = 0
    n = len(sample)
    for i, s in enumerate(sample):
        jid = s["jid"]
        npz = os.path.join(ARR, f"{jid}.npz")
        fail = os.path.join(ARR, f"{jid}.failed")
        if os.path.exists(npz) or os.path.exists(fail):
            continue
        res = {}
        try:
            for level in ("O", "M"):
                res[level] = get_level(jid, level, s[f"url_{level}"], s[f"md5_{level}"], scratch)
        except RuntimeError as e:
            progress.write("blocked", 5 + int(60 * i / n), f"download stopped at {jid}: {e}")
            print("STOP", e)
            return
        if res.get("O") is None or res.get("M") is None:
            open(fail, "w").write("download/parse failure; see manifest.csv\n")
        else:
            kw = {}
            for lv, r in res.items():
                kw[f"E_{lv}"] = r["E"].astype(np.float32)
                kw[f"e1_{lv}"] = r["e1"].astype(np.float32)
                kw[f"e2_{lv}"] = r["e2"].astype(np.float32)
                kw[f"e1first_{lv}"] = r["e1_first"].astype(np.float64)
                kw[f"Ere_equal_{lv}"] = np.array(bool(np.allclose(r["E_re"], r["E"])))
                for k in ("nblocks", "NELECT", "NBANDS", "CSHIFT", "volume"):
                    kw[f"{k}_{lv}"] = np.array(r[k], dtype=np.float64)
                kw[f"block_{lv}"] = np.array(r["block"])
            tmp = npz + ".tmp.npz"
            np.savez_compressed(tmp, **kw)
            os.replace(tmp, npz)
        done += 1
        k = sum(1 for x in os.listdir(ARR) if x.endswith(".npz") or x.endswith(".failed"))
        if k % 10 == 0:
            progress.write("running", 5 + int(60 * k / n),
                           f"downloaded {k}/{n} entries, {transferred() / 1e6:.0f} MB transferred")
        if max_entries and done >= max_entries:
            break
    k = sum(1 for x in os.listdir(ARR) if x.endswith(".npz") or x.endswith(".failed"))
    progress.write("running", 5 + int(60 * k / n), f"downloads finished {k}/{n}; {transferred() / 1e6:.0f} MB transferred")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else None)
