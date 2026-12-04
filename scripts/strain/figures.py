"""A-36 figures from the analysis CSVs (run analyze.py first). Usage: python scripts/strain/figures.py"""
import os, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
AN = os.path.join(C.OUTDIR, 'analysis'); FIG = os.path.join(C.OUTDIR, 'figures'); os.makedirs(FIG, exist_ok=True)
st = pd.read_csv(f'{AN}/states.csv'); pc = pd.read_csv(f'{AN}/per_crystal.csv'); est = pd.read_csv(f'{AN}/estimands.csv').set_index('statistic')
inc = set(pc['jid']); h = st[st['jid'].isin(inc) & st['state'].str.startswith('tb09_h')]
fig, ax = plt.subplots(1, 3, figsize=(13, 4))
t0 = h[h['pct'] == 0]
ax[0].scatter(t0['X'], t0['Y'], s=12, c='0.6', label='0 % across crystals')
for j, g in h.groupby('jid'):
    g = g.sort_values('pct'); ax[0].plot(g['X'], g['Y'], '-', lw=1)
ax[0].set_xlabel('ln E_g (TB09, eV)'); ax[0].set_ylabel('ln(eps_inf - 1)'); ax[0].set_title('strain paths (lines) and cross-section (dots)')
ax[1].hist(pc['beta_i'].clip(-10, 10), bins=30, color='C0', alpha=.7, label='raw'); ax[1].hist(pc['beta_i_Z'].clip(-10, 10), bins=30, color='C1', alpha=.5, label='density-corrected')
ax[1].set_xlabel('per-crystal slope (clipped to +/-10)'); ax[1].legend()
keys = ['beta_strain', 'beta_strain_Z', 'beta_B', 'beta_B_Z', 'beta_B_PBE', 'beta_swap', 'beta_biax', 'beta_scc3', 'beta_fix3_on_scc_set']
e = est.loc[[k for k in keys if k in est.index]]
ax[2].errorbar(e['estimate'], range(len(e)), xerr=[e['estimate'] - e['ci_lo'], e['ci_hi'] - e['estimate']], fmt='o')
ax[2].set_yticks(range(len(e))); ax[2].set_yticklabels(e.index); ax[2].axvline(0, c='k', lw=.5); ax[2].set_xlabel('slope (95 % crystal-bootstrap CI)')
fig.tight_layout(); fig.savefig(f'{FIG}/fig_strain_slopes.png', dpi=200); fig.savefig(f'{FIG}/fig_strain_slopes.pdf')
print('figures written to', FIG)
