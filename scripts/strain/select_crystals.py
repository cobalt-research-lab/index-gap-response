"""Deterministic, seeded, stratified selection of the A-36 strain sample (no DFT, no permittivity-gap statistics).

Rule (A-36 §3):
  pool    = P_all entries of the frozen analysis table with nat <= NATMAX, |magmom| < 0.05 mu_B, all elements having
            GPAW LDA and PBE setups, reduced formula not in the pilot formulas; one entry per reduced formula
            (lowest JARVIS formation energy per atom, ties by jid).
  groups  = L (P_L) and N (P_all \\ P_L); targets 30 and 20.
  strata  = family (7 anion families of the paper) x tercile of the JARVIS TB-mBJ gap, terciles within each group pool.
  order   = rng = numpy.random.default_rng([20261201, 36]); per group, the non-empty strata are put in random order and
            the entries inside each stratum are shuffled; round-robin over strata (one entry per stratum per round)
            gives a complete ordered list. The first `target` entries are the sample, the rest the ordered reserve.
  run     = run order of the 50 sampled crystals: a random permutation drawn next from the same generator.
Usage: python scripts/strain/select_crystals.py [--natmax 6]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

TABLE = os.path.join(C.ROOT, 'results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz')
SETUPS = os.path.join(C.ROOT, '.gpaw_env/venv/lib/python3.13/site-packages/gpaw_data/setups')
PILOT_FORMULAS = {'Si', 'MgO', 'C', 'AlN', 'O2Ti'}   # feasibility pilots (Si, MgO, C) and A-36 timing pilots
TARGET = {'L': 30, 'N': 20}
SEED = [20261201, 36]


def setups_ok(elements):
    have = set(os.listdir(SETUPS))
    return all(any(f.startswith(f'{e}.') and f.endswith(f'.{x}.gz') for f in have) for e in elements.split()
               for x in ('LDA', 'PBE'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--natmax', type=int, default=6)
    args = ap.parse_args()
    t = pd.read_csv(TABLE)
    t = t[t['pop__P_all']].copy()
    n0 = len(t)
    t = t[t['nat'] <= args.natmax]
    t = t[t['magmom'].abs().fillna(0) < 0.05]
    t = t[t['elements'].map(setups_ok)]
    t = t[~t['formula'].isin(PILOT_FORMULAS)]
    t = t.sort_values(['formula', 'E_form', 'jid']).groupby('formula', as_index=False).head(1)
    t['group'] = np.where(t['pop__P_L'], 'L', 'N')
    rng = np.random.default_rng(SEED)
    rows = []
    for g in ['L', 'N']:
        p = t[t['group'] == g].copy()
        q = p['Eg_M'].quantile([1 / 3, 2 / 3]).values
        p['gap_tercile'] = np.where(p['Eg_M'] <= q[0], 1, np.where(p['Eg_M'] <= q[1], 2, 3))
        cells = sorted(p.groupby(['family', 'gap_tercile']).groups.keys())
        cells = [cells[i] for i in rng.permutation(len(cells))]
        lists = []
        for c in cells:
            sub = p[(p['family'] == c[0]) & (p['gap_tercile'] == c[1])].sort_values('jid')
            lists.append(list(sub.iloc[rng.permutation(len(sub))]['jid']))
        order = []
        r = 0
        while any(r < len(x) for x in lists):
            order += [x[r] for x in lists if r < len(x)]
            r += 1
        for i, j in enumerate(order):
            e = p[p['jid'] == j].iloc[0]
            rows.append({'jid': j, 'group': g, 'rank_in_group': i + 1,
                         'role': 'sample' if i < TARGET[g] else 'reserve', 'formula': e['formula'],
                         'formula_jarvis': e['formula_jarvis'], 'nat': int(e['nat']), 'spg': int(e['spg']),
                         'family': e['family'], 'gap_tercile': int(e['gap_tercile']),
                         'gap_tercile_edges_eV': f'{q[0]:.3f}|{q[1]:.3f}', 'Eg_M_jarvis': e['Eg_M'],
                         'eps_M_jarvis': e['eps_M'], 'elements': e['elements']})
    s = pd.DataFrame(rows)
    samp = s[s['role'] == 'sample']
    perm = rng.permutation(len(samp))
    run = {j: k + 1 for k, j in enumerate(samp['jid'].values[perm])}
    s['run_order'] = s['jid'].map(run)
    out = C.SAMPLE
    os.makedirs(os.path.dirname(out), exist_ok=True)
    s.to_csv(out, index=False)
    print(f'P_all {n0}; eligible pool L={sum(t.group == "L")} N={sum(t.group == "N")} formulas; '
          f'sample {len(samp)}; reserves {len(s) - len(samp)} -> {out}')
    print(samp.groupby(['group', 'family']).size().to_string())
    print(samp.groupby(['group', 'gap_tercile']).size().to_string())
    print(samp['nat'].value_counts().sort_index().to_dict())


if __name__ == '__main__':
    main()
