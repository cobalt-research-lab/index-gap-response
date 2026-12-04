"""Figures for the local-field benchmark, drawn only from the CSVs in results/revision/rpa/analysis/.
Usage: python3 scripts/rpa/figures_rpa.py
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
AN = os.path.join(ROOT, 'results/revision/rpa/analysis')
FIG = os.path.join(ROOT, 'results/revision/rpa/figures')


def main():
    os.makedirs(FIG, exist_ok=True)
    per = pd.read_csv(os.path.join(AN, 'lf_per_crystal.csv'))
    st = pd.read_csv(os.path.join(AN, 'lf_states.csv'))
    st = st[st['jid'].isin(per['jid'])]
    B = pd.read_csv(os.path.join(AN, 'local_fields.csv')).set_index('statistic')
    per = per.sort_values('ratio_+0')

    # 1. eps_LF / eps_IPA per crystal at -2, 0, +2 %
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for p, m, c in [('-2', 'v', '#1f77b4'), ('+0', 'o', '#222222'), ('+2', '^', '#d62728')]:
        ax.plot(range(len(per)), per[f'ratio_{p}'], m, color=c, label=f'{p} %', ms=5, alpha=0.85)
    r = B.loc['mean_ratio_LF_IPA_0']
    ax.axhline(r['estimate'], color='#222222', lw=1)
    ax.axhspan(r['ci_lo'], r['ci_hi'], color='#999999', alpha=0.25, lw=0,
               label=f'mean at 0 %: {r["estimate"]:.3f} [{r["ci_lo"]:.3f}, {r["ci_hi"]:.3f}]')
    ax.set_xticks(range(len(per))); ax.set_xticklabels(per['formula'], rotation=60, ha='right', fontsize=8)
    ax.set_ylabel(r'$\varepsilon_\infty^{LF}/\varepsilon_\infty^{IPA}$ (TB09, RPA 50 eV)')
    ax.legend(fontsize=7, frameon=False); fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'lf_ratio_per_crystal.png'), dpi=200); fig.savefig(os.path.join(FIG, 'lf_ratio_per_crystal.pdf'))
    plt.close(fig)

    # 2. per-crystal strain slopes, LF vs IPA
    fig, ax = plt.subplots(figsize=(4.2, 4.0))
    ax.plot(per['beta_i_IPA'], per['beta_i_LF'], 'o', color='#1f77b4', ms=5)
    lo = min(per['beta_i_IPA'].min(), per['beta_i_LF'].min()); hi = max(per['beta_i_IPA'].max(), per['beta_i_LF'].max())
    pad = 0.05 * (hi - lo + 1e-9)
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color='#777777', lw=1, ls='--', label='y = x')
    d = B.loc['LF_minus_IPA']
    ax.plot(B.loc['beta_IPA_lf3', 'estimate'], B.loc['beta_LF_lf3', 'estimate'], 's', color='#d62728', ms=7,
            label=f'FE slopes; LF−IPA = {d["estimate"]:.3f} [{d["ci_lo"]:.3f}, {d["ci_hi"]:.3f}]')
    ax.set_xlabel(r'slope of ln($\varepsilon^{IPA}$−1) on ln $E_g$'); ax.set_ylabel(r'slope of ln($\varepsilon^{LF}$−1) on ln $E_g$')
    ax.legend(fontsize=7, frameon=False); fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'lf_strain_slopes.png'), dpi=200); fig.savefig(os.path.join(FIG, 'lf_strain_slopes.pdf'))
    plt.close(fig)

    # 3. Y vs X for every crystal, IPA (open) and LF (filled), strain states joined
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    for j, g in st.sort_values('pct').groupby('jid'):
        l, = ax.plot(g['X'], g['Y_IPA'], 'o-', mfc='none', ms=4, lw=0.8)
        ax.plot(g['X'], g['Y_LF'], 'o-', color=l.get_color(), ms=4, lw=0.8)
    ax.set_xlabel(r'ln $E_g$ (TB09 fundamental gap, eV)'); ax.set_ylabel(r'ln($\varepsilon_\infty$−1)')
    ax.set_title('open: IPA, filled: RPA local fields; −2, 0, +2 % hydrostatic', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'lf_Y_vs_X.png'), dpi=200); fig.savefig(os.path.join(FIG, 'lf_Y_vs_X.pdf'))
    plt.close(fig)


if __name__ == '__main__':
    main()
