"""A-40 figures from the analysis_a40 CSVs (run analyze_a40.py first). Usage: python scripts/strain/figures_a40.py"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

AN = os.path.join(C.OUTDIR, 'analysis_a40')
FIG = os.path.join(C.OUTDIR, 'figures_a40')
os.makedirs(FIG, exist_ok=True)
st = pd.read_csv(f'{AN}/states.csv')
pc = pd.read_csv(f'{AN}/per_crystal.csv')
est = pd.read_csv(f'{AN}/estimands.csv').set_index('statistic')
inc = list(pc['jid'])
lab = dict(zip(pc['jid'], pc['formula']))
h = st[st['jid'].isin(inc) & st['state'].str.startswith('tb09_h') & (st['status'] == 'ok')]
pb = st[st['jid'].isin(inc) & (st['state'] == 'pbe_h+0.0') & (st['status'] == 'ok')]
n = len(inc)

fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
for i, (j, g) in enumerate(h.groupby('jid')):
    g = g.sort_values('pct')
    col = f'C{i % 10}'
    ax[0].plot(g['X'], g['Y'], '-o', ms=2.5, lw=1, c=col, label=lab.get(j, j))
    z = g[g['pct'] == 0]
    ax[0].plot(z['X'], z['Y'], 's', ms=6, c=col, mec='k')
    p = pb[pb['jid'] == j]
    if len(p):
        ax[0].plot(p['X'], p['Y'], '^', ms=6, c=col, mec='k')
        ax[0].plot([p['X'].iloc[0], z['X'].iloc[0]], [p['Y'].iloc[0], z['Y'].iloc[0]], ':', c=col, lw=1)
ax[0].set_xlabel('X = ln E_g (fundamental, eV)')
ax[0].set_ylabel('Y = ln(eps_inf - 1), IPA')
ax[0].set_title(f'TB09 strain paths -3..+3 % (lines), 0 % (squares),\nPBE 0 % (triangles, dotted = level swap); n = {n}', fontsize=9)
ax[0].legend(fontsize=7, loc='best')

ax[1].axhline(0, c='k', lw=.5)
x = np.arange(n)
ax[1].bar(x - 0.2, pc['beta_i'], 0.4, label='raw (Y on X)')
ax[1].bar(x + 0.2, pc['beta_i_Z'], 0.4, label='density-corrected (Z on X)')
ax[1].set_xticks(x); ax[1].set_xticklabels([lab.get(j, j) for j in pc['jid']], rotation=45, ha='right', fontsize=8)
ax[1].set_ylabel('per-crystal OLS strain slope')
ax[1].legend(fontsize=8)

keys = ['beta_strain', 'beta_strain_Z', 'beta_B', 'beta_B_Z', 'beta_B_PBE', 'beta_swap', 'delta', 'delta_Z',
        'strain_minus_swap', 'strainZ_minus_swap']
e = est.loc[[k for k in keys if k in est.index and np.isfinite(est.loc[k, 'estimate'])]]
yy = np.arange(len(e))[::-1]
ax[2].errorbar(e['estimate'], yy, xerr=[e['estimate'] - e['ci_lo'], e['ci_hi'] - e['estimate']], fmt='o', capsize=3)
ax[2].set_yticks(yy); ax[2].set_yticklabels(e.index, fontsize=8)
ax[2].axvline(0, c='k', lw=.5)
for v in (-0.15, 0.15):
    ax[2].axvline(v, c='0.6', lw=.5, ls='--')
ax[2].set_xlabel('estimate (95 % crystal-bootstrap percentile CI)')
ax[2].set_title(f'partial A-36 under A-40 (n = {n} crystals)', fontsize=9)
fig.tight_layout()
fig.savefig(f'{FIG}/fig_a40_strain_partial.png', dpi=200)
fig.savefig(f'{FIG}/fig_a40_strain_partial.pdf')
print('figures written to', FIG)
