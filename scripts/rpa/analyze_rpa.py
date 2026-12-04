"""A-36 §7 local-field estimands from results/revision/rpa/runs -> CSVs in results/revision/rpa/analysis/.

Estimators, bootstrap (4,000 crystal resamples, seed tag 'lf') and decision rule are imported read-only from
scripts/strain/analyze.py (fe_slope, lf_stats, boot, verdict), so the numbers are those the frozen analysis defines.
Extra descriptive statistics (marked 'extra' in the CSV) are added on top.
Usage: python3 scripts/rpa/analyze_rpa.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts', 'strain'))
sys.path.insert(0, os.path.join(ROOT, 'scripts', 'rpa'))
import common as C  # noqa: E402
import analyze as A  # noqa: E402  (read-only import of the frozen estimators)
import driver_rpa as D  # noqa: E402

AN = os.path.join(D.RPA, 'analysis')
FROZEN = {'beta_IPA_lf3', 'beta_LF_lf3', 'LF_minus_IPA', 'beta_IPA_lf3_Z', 'beta_LF_lf3_Z', 'mean_ratio_LF_IPA_0'}


def collect():
    s = pd.read_csv(C.SAMPLE).set_index('jid')
    pool = C.load_pool()
    order = D.run_order()
    members = [j for j in order if not D.excluded(j)][:D.N_LF]
    last = order.index(members[-1]) if members else -1
    crys, rows = [], []
    for k, j in enumerate(order[:last + 1]):
        d = os.path.join(D.RUNS, j)
        ex = None
        if os.path.exists(os.path.join(C.RUNDIR, j, 'EXCLUDED.json')):
            ex = 'strain: ' + json.load(open(os.path.join(C.RUNDIR, j, 'EXCLUDED.json')))['reason']
        elif os.path.exists(os.path.join(d, 'EXCLUDED_provisional.json')):
            ex = 'rpa run: ' + json.load(open(os.path.join(d, 'EXCLUDED_provisional.json')))['reason']
        elif D.n_errors(j) >= D.MAX_TRIES:
            ex = 'code error twice (tracebacks in runs/<JID>/ERROR_*.json)'
        src = json.load(open(os.path.join(d, 'source.json'))) if os.path.exists(os.path.join(d, 'source.json')) else {}
        nv = sum(A.VALENCE_A[e] for e in pool[j]['elements'])
        crys.append({'run_order_pos': k + 1, 'jid': j, 'formula': s.loc[j, 'formula'], 'group': s.loc[j, 'group'],
                     'nat': s.loc[j, 'nat'], 'in_lf_set': j in members, 'lf_rank': members.index(j) + 1 if j in members else None,
                     'excluded': ex, 'lf_done': D.done(j),
                     'strain_complete': os.path.exists(os.path.join(C.RUNDIR, j, 'COMPLETE.json')),
                     'ladder_source': src.get('ladder_source'), 'c0': src.get('c0'), 'mesh': src.get('mesh'),
                     'nbands': src.get('nbands'), 'k_converged': src.get('k_converged'), 'Nv_A': nv})
        for p in C.LF_STATES:
            f = os.path.join(d, f'lf_h{p:+.1f}.json')
            if not os.path.exists(f):
                continue
            r = json.load(open(f))
            row = {'jid': j, 'pct': p, 'status': r.get('status'), 'volume': r.get('volume'),
                   'Eg_fund': r.get('Eg_fund'), 'Eg_dir': r.get('Eg_dir'), 'eps_IPA_hilbert': r.get('eps'),
                   'tb09_c': r.get('tb09_c'), 'scf_niter': [a['niter'] for a in r['scf']['attempts']],
                   't_total_s': r.get('t_total_s')}
            for ec in (50, 100):
                for src_state in ([r] + ([json.load(open(os.path.join(d, 'lf_h+0.0_ecut100.json')))]
                                         if p == 0 and os.path.exists(os.path.join(d, 'lf_h+0.0_ecut100.json')) else [])):
                    if f'lf{ec}' in src_state:
                        q = src_state[f'lf{ec}']
                        row[f'eps_LF_{ec}'] = q['eps_LF']; row[f'eps_NLF_{ec}'] = q['eps_NLF']
                        for i, ax in enumerate('xyz'):
                            row[f'eps_LF_{ec}_{ax}'] = q['eps_LF_xyz'][i]; row[f'eps_NLF_{ec}_{ax}'] = q['eps_NLF_xyz'][i]
                        row[f't_lf{ec}_s'] = q['t_s']
            rows.append(row)
    cr = pd.DataFrame(crys)
    st = pd.DataFrame(rows)
    if len(st):
        st = st.merge(cr[['jid', 'Nv_A']], on='jid')
        st['hbar_wp'] = C.HBAR_WP_CONST * np.sqrt(st['Nv_A'] / st['volume'])
        st['X'] = np.log(st['Eg_fund'].clip(lower=1e-6))
        st['Y_LF'] = np.log(st['eps_LF_50'] - 1); st['Y_IPA'] = np.log(st['eps_NLF_50'] - 1)
        st['ratio_LF_IPA'] = st['eps_LF_50'] / st['eps_NLF_50']
    return cr, st


def lf_stats_ext(P, jids):
    out = A.lf_stats(P, jids)
    L = [P[j]['lf'] for j in jids]
    for p in C.LF_STATES:
        out[f'extra_mean_ratio_LF_IPA_{p:+.0f}'] = float(np.mean([d.loc[d['pct'] == p, 'eps_LF_50'].iloc[0] /
                                                                  d.loc[d['pct'] == p, 'eps_NLF_50'].iloc[0] for d in L]))
    out['extra_mean_dY_LF_minus_IPA_0'] = float(np.mean([np.log(d.loc[d['pct'] == 0, 'eps_LF_50'].iloc[0] - 1) -
                                                         np.log(d.loc[d['pct'] == 0, 'eps_NLF_50'].iloc[0] - 1) for d in L]))
    out['extra_beta_IPA_hilbert_lf3'] = A.fe_slope([d.assign(YH=np.log(d['eps_IPA_hilbert'] - 1)) for d in L], 'YH', 'X')
    return out


def main():
    os.makedirs(AN, exist_ok=True)
    cr, st = collect()
    cr.to_csv(os.path.join(AN, 'lf_crystals.csv'), index=False)
    st.to_csv(os.path.join(AN, 'lf_states.csv'), index=False)
    jl = [j for j in cr.loc[cr['in_lf_set'] & cr['lf_done'], 'jid']]
    P = {}
    for j in jl:
        d = st[(st['jid'] == j)].sort_values('pct')
        if len(d) == 3 and (d['status'] == 'ok').all() and d['eps_LF_50'].notna().all():
            P[j] = {'lf': d.reset_index(drop=True)}
    jl = [j for j in jl if j in P]
    per = []
    for j in jl:
        d = P[j]['lf']
        per.append({'jid': j, 'formula': cr.set_index('jid').loc[j, 'formula'],
                    'beta_i_LF': A.ols_slope(d['X'], d['Y_LF']), 'beta_i_IPA': A.ols_slope(d['X'], d['Y_IPA']),
                    'dlnEg_dstrain': A.ols_slope(d['pct'] / 100, d['X']),
                    **{f'ratio_{p:+.0f}': float(d.loc[d['pct'] == p, 'ratio_LF_IPA'].iloc[0]) for p in C.LF_STATES},
                    'eps_IPA_0': float(d.loc[d['pct'] == 0, 'eps_NLF_50'].iloc[0]),
                    'eps_LF_0': float(d.loc[d['pct'] == 0, 'eps_LF_50'].iloc[0]),
                    'Eg_0': float(d.loc[d['pct'] == 0, 'Eg_fund'].iloc[0]),
                    'SXX_within': float(((d['X'] - d['X'].mean()) ** 2).sum())})
    per = pd.DataFrame(per)
    if len(per):
        per['beta_i_diff'] = per['beta_i_LF'] - per['beta_i_IPA']
    per.to_csv(os.path.join(AN, 'lf_per_crystal.csv'), index=False)
    chk = st[(st['pct'] == 0) & st.get('eps_LF_100', pd.Series(np.nan, index=st.index)).notna()] if len(st) else st
    if len(chk):
        chk = chk[['jid', 'eps_NLF_50', 'eps_LF_50', 'eps_NLF_100', 'eps_LF_100']].assign(
            rel_change_LF_100_vs_50=lambda x: x['eps_LF_100'] / x['eps_LF_50'] - 1)
    chk.to_csv(os.path.join(AN, 'lf_ecut_check.csv'), index=False)
    if len(jl) >= 3:
        B = A.boot(lf_stats_ext, P, jl, 'lf')
        B.insert(1, 'n_crystals', len(jl))
        B.insert(2, 'kind', np.where(B['statistic'].isin(FROZEN), 'frozen (A-36 §7)', 'extra (descriptive)'))
        r = B.set_index('statistic').loc['LF_minus_IPA']
        B['verdict'] = np.where(B['statistic'] == 'LF_minus_IPA',
                                A.verdict(r['estimate'], r['ci_lo'], r['ci_hi'], r['p_boot_two_sided_zero']), '')
        B.to_csv(os.path.join(AN, 'local_fields.csv'), index=False)
        loo = [lf_stats_ext(P, [k for k in jl if k != j])['LF_minus_IPA'] for j in jl]
        pd.DataFrame({'left_out': jl, 'LF_minus_IPA': loo}).to_csv(os.path.join(AN, 'lf_leave_one_out.csv'), index=False)
        print(B[['statistic', 'n_crystals', 'estimate', 'ci_lo', 'ci_hi', 'verdict']].to_string())
    print(f'{len(jl)} analysable crystals: {jl}')


if __name__ == '__main__':
    main()
