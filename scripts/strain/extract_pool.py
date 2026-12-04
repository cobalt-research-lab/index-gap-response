"""Extract the candidate pool for the A-36 strain study (no DFT, no permittivity-gap statistics).

Reads the frozen analysis table (P_all, P_L membership, family, JARVIS gaps) and the JARVIS dft_3d release on disk,
and writes the OptB88vdW-relaxed structures of every P_all entry with nat <= 10 to
results/revision/strain/inputs/pool_structures.json.gz. Usage: python scripts/strain/extract_pool.py
"""
import gzip
import json
import os
import sys
import zipfile

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
TABLE = os.path.join(ROOT, 'results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz')
JZIP = os.path.join(ROOT, 'data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip')
OUT = os.path.join(ROOT, 'results/revision/strain/inputs/pool_structures.json.gz')


def main():
    t = pd.read_csv(TABLE)
    t = t[t['pop__P_all'] & (t['nat'] <= 10)]
    keep = set(t['jid'])
    with zipfile.ZipFile(JZIP) as z:
        recs = json.loads(z.read(z.namelist()[0]))
    out = {}
    for d in recs:
        if d['jid'] in keep:
            a = d['atoms']
            out[d['jid']] = {'lattice_mat': a['lattice_mat'], 'coords': a['coords'], 'elements': a['elements'],
                             'cartesian': bool(a.get('cartesian', False)), 'magmom_outcar': d.get('magmom_outcar'),
                             'formula_jarvis': d.get('formula'), 'spg_number': d.get('spg_number')}
    del recs
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with gzip.open(OUT, 'wt') as f:
        json.dump(out, f)
    print(len(keep), 'in table;', len(out), 'structures written to', OUT)
    if len(out) != len(keep):
        sys.exit('missing structures')


if __name__ == '__main__':
    main()
