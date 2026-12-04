"""A-40 partial analysis of the A-36 primary estimands (research/AMENDMENT_A40_time_limited_completion.md).

Reuses the frozen A-36 estimators in analyze.py unchanged (collect, fe_slope, ols_slope, fd_origin, stats, boot,
verdict, Holm over delta and delta_Z). Changes, all fixed by A-40 before any estimand was computed:
  * crystal set: the 8 A-40 crystals only; a crystal is analysable when it is not excluded under the frozen A-36 rule
    (TB09 SCF failure at any hydrostatic state, TB09 fundamental gap <= 0.1 eV at any hydrostatic state) and has
    tb09_ladder + all 7 hydrostatic TB09 states + pbe_ladder/pbe_h+0.0 finished (status ok);
  * deferred secondaries are not estimated: biaxial, self-consistent c and local-field panels are set to None, so
    their statistics are NaN and are not reported;
  * bootstrap seed tag 'A40_primary' (generator default_rng([20261201, crc32('A36'), crc32('A40_primary')])).
Usage: python scripts/strain/analyze_a40.py  -> results/revision/strain/analysis_a40/*.csv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A  # noqa: E402
import common as C  # noqa: E402

A40_JIDS = ['JVASP-3690', 'JVASP-36531', 'JVASP-117700', 'JVASP-36650', 'JVASP-51015', 'JVASP-35159',
            'JVASP-56283', 'JVASP-133773']
HSTATES = [C.state_name('tb09', 'h', p) for p in C.HYDRO]
OUT = os.path.join(C.OUTDIR, 'analysis_a40')
REPORT = ['beta_strain', 'beta_strain_Z', 'beta_B', 'beta_B_Z', 'delta', 'delta_Z', 'ratio', 'ratio_Z',
          'beta_B_PBE', 'beta_B_TB09_on_PBE_set', 'beta_swap', 'strain_minus_swap', 'strainZ_minus_swap',
          'swap_over_B', 'delta_swap', 'delta_swap_PBEbetween',
          'beta_strain_dir', 'beta_strain_Z_dir', 'beta_B_dir', 'beta_B_Z_dir', 'delta_dir', 'delta_Z_dir',
          'beta_swap_dir']


def status_of(jid, st):
    d = os.path.join(C.RUNDIR, jid)
    s = st[(st['jid'] == jid)]
    if os.path.exists(os.path.join(d, 'EXCLUDED.json')):
        return 'excluded_A36_rule', 'EXCLUDED.json present'
    h = s[s['state'].isin(HSTATES)]
    bad = h[h['status'] != 'ok']
    if len(bad):
        return 'excluded_A36_rule', f'TB09 SCF failed at {", ".join(bad["state"])}'
    hm = h[(h['status'] == 'ok') & (h['Eg_fund'] <= C.METAL_GAP)]
    if len(hm):
        return 'excluded_A36_rule', f'metallization (Eg_fund <= {C.METAL_GAP} eV) at {", ".join(hm["state"])}'
    lad = os.path.join(d, 'tb09_ladder.json')
    if not (os.path.exists(lad) and json.load(open(lad)).get('status') == 'ok'):
        return 'incomplete', 'no ok tb09_ladder'
    missing = [x for x in HSTATES if x not in set(h['state'])]
    pb = s[s['state'] == 'pbe_h+0.0']
    if not len(pb) or pb.iloc[0]['status'] != 'ok':
        missing.append('pbe_h+0.0')
    if missing:
        return 'incomplete', 'missing ' + ', '.join(missing)
    return 'analysable', ''


def main():
    os.makedirs(OUT, exist_ok=True)
    st, cr = A.collect()
    st = st[st['jid'].isin(A40_JIDS)].copy()
    cr = cr[cr['jid'].isin(A40_JIDS)].copy()
    host = {}
    for _, r in st.iterrows():
        f = os.path.join(C.RUNDIR, r['jid'], f"{r['state']}.json")
        host[(r['jid'], r['state'])] = json.load(open(f)).get('host', 'mac')
    st['host'] = [host[(a, b)] for a, b in zip(st['jid'], st['state'])]
    ss = [status_of(j, st) for j in cr['jid']]
    cr['a40_status'] = [s[0] for s in ss]
    cr['a40_reason'] = [s[1] for s in ss]
    cr['complete'] = cr['a40_status'] == 'analysable'       # A-40 inclusion rule replaces COMPLETE.json
    cr['excluded'] = cr['a40_status'] == 'excluded_A36_rule'
    st.to_csv(os.path.join(OUT, 'states.csv'), index=False)
    P = A.build_panels(st, cr)
    for j in P:
        P[j]['biax'] = None; P[j]['scc'] = None; P[j]['lf'] = None   # deferred under A-40
    jids = sorted(P)
    cr['in_primary_analysis'] = cr['jid'].isin(jids)
    cr['pbe_valid'] = cr['jid'].map(lambda j: P[j]['pbe'] is not None if j in P else False)
    cr.to_csv(os.path.join(OUT, 'crystals.csv'), index=False)
    if len(jids) < 2:
        print(f'only {len(jids)} analysable crystals; no estimand computed'); return
    pc = []
    for j in jids:
        h = P[j]['hyd']
        pc.append({'jid': j, 'beta_i': A.ols_slope(h['X'], h['Y']), 'beta_i_Z': A.ols_slope(h['X'], h['Z']),
                   'beta_i_dir': A.ols_slope(h['Xd'], h['Y']), 'dlnEg_dstrain': A.ols_slope(h['pct'] / 100, h['X']),
                   'dlnEgdir_dstrain': A.ols_slope(h['pct'] / 100, h['Xd']),
                   'dY_dstrain': A.ols_slope(h['pct'] / 100, h['Y']), 'range_X': h['X'].max() - h['X'].min(),
                   'SXX_within': float(((h['X'] - h['X'].mean()) ** 2).sum()),
                   'R2_YX': float(np.corrcoef(h['X'], h['Y'])[0, 1] ** 2),
                   'Eg0': P[j]['t0']['Eg_fund'], 'Egdir0': P[j]['t0']['Eg_dir'], 'eps0': P[j]['t0']['eps'],
                   'Eg0_PBE': P[j]['pbe']['Eg_fund'] if P[j]['pbe'] is not None else np.nan,
                   'eps0_PBE': P[j]['pbe']['eps'] if P[j]['pbe'] is not None else np.nan})
    pc = pd.DataFrame(pc).merge(cr, on='jid', how='left')
    pc.to_csv(os.path.join(OUT, 'per_crystal.csv'), index=False)
    B = A.boot(A.stats, P, jids, 'A40_primary')
    co = B.set_index('statistic').loc[['delta', 'delta_Z'], 'p_boot_two_sided_zero'].sort_values()
    holm, run, m = {}, 0, len(co)
    for k, (name, p) in enumerate(co.items()):
        run = max(run, min(1, (m - k) * p)); holm[name] = run
    B['p_holm_coprimary'] = B['statistic'].map(holm)
    rules = {}
    for k in ['delta', 'delta_Z', 'strain_minus_swap', 'strainZ_minus_swap', 'delta_dir', 'delta_Z_dir', 'delta_swap']:
        r = B.set_index('statistic').loc[k]
        rules[k] = A.verdict(r['estimate'], r['ci_lo'], r['ci_hi'], holm.get(k, r['p_boot_two_sided_zero']))
    B['verdict_A36_rule_partial'] = B['statistic'].map(rules).fillna('')
    B = B[B['statistic'].isin(REPORT)].copy()
    B['order'] = B['statistic'].map({k: i for i, k in enumerate(REPORT)}); B = B.sort_values('order').drop(columns='order')
    if len(jids) < 3:   # A-40a pilot: cross-material slopes (and everything built on them) need n >= 3
        cross = [k for k in REPORT if k.startswith(('beta_B', 'delta', 'ratio', 'swap_over_B'))]
        B.loc[B['statistic'].isin(cross), ['estimate', 'ci_lo', 'ci_hi', 'boot_se', 'p_boot_two_sided_zero']] = np.nan
        B.loc[B['statistic'].isin(cross), 'verdict_A36_rule_partial'] = 'not estimated (n < 3, A-40a)'
    B['label'] = 'pilot (A-40a, n < 3)' if len(jids) < 3 else 'partial A-36 (A-40, n <= 8)'
    B.insert(1, 'n_crystals', len(jids))
    B['n_crystals_pbe'] = int(cr['pbe_valid'].sum())
    B['crystals'] = ';'.join(jids)
    B.to_csv(os.path.join(OUT, 'estimands.csv'), index=False)
    loo = [{'left_out': j, **{k: v for k, v in A.stats(P, [x for x in jids if x != j]).items()
                               if k in ('beta_strain', 'beta_strain_Z', 'beta_B', 'beta_B_Z', 'delta', 'delta_Z',
                                        'beta_swap', 'strain_minus_swap', 'strainZ_minus_swap')}} for j in jids]
    pd.DataFrame(loo).to_csv(os.path.join(OUT, 'leave_one_out.csv'), index=False)
    print(B[['statistic', 'n_crystals', 'estimate', 'ci_lo', 'ci_hi', 'n_valid_draws',
             'verdict_A36_rule_partial']].to_string())


if __name__ == '__main__':
    main()
