"""Atomic live-progress writer for review/progress.d/spectra.json (write .tmp then rename)."""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PATH = os.path.join(ROOT, "review", "progress.d", "spectra.json")


def write(status, pct, note):
    d = {"stage": 3, "name": "JARVIS spectra (~300 entries)", "status": status, "pct": int(pct), "note": note}
    tmp = PATH + ".tmp"
    with open(tmp, "w") as f:
        json.dump(d, f)
    os.replace(tmp, PATH)


if __name__ == "__main__":
    write(sys.argv[1], int(sys.argv[2]), sys.argv[3])
