"""A-36 analysis: collect per-state JSON results into CSVs, estimate the frozen estimands with crystal-bootstrap CIs.

Usage: python scripts/strain/analyze.py   (reads results/revision/strain/runs, writes results/revision/strain/analysis/)
Estimands and rules: research/AMENDMENT_A36_strain_design.md §5-6. Nothing here is tuned to results.
"""
import glob
import json
import os
import sys
import zlib

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

sys.path.insert(0, os.path.join(C.ROOT, 'src'))
from pennresp.constants import VALENCE_A  # noqa: E402

AN = os.path.join(C.OUTDIR, 'analysis')
N_BOOT = 4000
MARGIN = 0.15
RNG_SEED = [20261201, zlib.crc32(b'A36')]


# ------------------------------------------------------------------ collection
def collect():
    s = pd.read_csv(C.SAMPLE)
    meta = s.set_index('jid')
    pool = C.load_pool()
    rows, crystals = [], []
    for d in sorted(glob.glob(os.path.join(C.RUNDIR, 'JVASP-*'))):
        jid = os.path.basename(d)
        excl = os.path.join(d, 'EXCLUDED.json')
        lad = os.path.join(d, 'tb09_ladder.json')
        info = {'jid': jid, 'group': meta.loc[jid, 'group'], 'formula': meta.loc[jid, 'formula'],
                'family': meta.loc[jid, 'family'], 'nat': int(meta.loc[jid, 'nat']),
                'role': meta.loc[jid, 'role'], 'run_order': meta.loc[jid, 'run_order'],
                'excluded': os.path.exists(excl), 'complete': os.path.exists(os.path.join(d, 'COMPLETE.json')),
                'exclusion_reason': json.load(open(excl))['reason'] if os.path.exists(excl) else ''}
        els = pool[jid]['elements']
        info['Nv_A'] = sum(VALENCE_A[e] for e in els)
        if os.path.exists(lad):
            L = json.load(open(lad))
            if L.get('status') == 'ok':
                ch = L['ladder'][L['chosen']]
                info.update({'tb09_c0': L['scf']['tb09_c'], 'mesh_tb09': 'x'.join(map(str, ch['mesh'])),
                             'k_density_tb09': ch['density'], 'k_converged_tb09': L['k_converged'],
                             'nbands': L['nbands'], 'n_occ': L['n_occ'], 'n_electrons_paw': L['scf']['n_electrons']})
        pl = os.path.join(d, 'pbe_ladder.json')
        if os.path.exists(pl):
            L = json.load(open(pl))
            if L.get('status') == 'ok':
                ch = L['ladder'][L['chosen']]
                info.update({'mesh_pbe': 'x'.join(map(str, ch['mesh'])), 'k_density_pbe': ch['density'],
                             'k_converged_pbe': L['k_converged']})
        crystals.append(info)
        for f in glob.glob(os.path.join(d, '*.json')):
            b = os.path.basename(f)[:-5]
            if b.endswith('_ladder') or b.isupper() or b.startswith(('COMPLETE', 'EXCLUDED', 'ERROR')):
                continue
            r = json.load(open(f))
            if r.get('status') != 'ok':
                rows.append({'jid': jid, 'state': b, 'status': r.get('status')})
                continue
            row = {'jid': jid, 'state': b, 'status': 'ok', 'level': r['level'], 'kind': r['kind'], 'pct': r['pct'],
                   'c_mode': r.get('c_mode'), 'tb09_c': r.get('tb09_c'), 'volume': r['volume'],
                   'Eg_fund': r['Eg_fund'], 'Eg_dir': r['Eg_dir'], 'eps': r['eps'],
                   'eps_x': r['eps_xyz'][0], 'eps_y': r['eps_xyz'][1], 'eps_z': r['eps_xyz'][2],
                   'mesh': 'x'.join(map(str, r['mesh'])), 'nbands': r['nbands'],
                   'scf_niter': sum(a['niter'] or 0 for a in r['scf']['attempts']),
                   'scf_mixer_fallback': len(r['scf']['attempts']) > 1}
            for k in ('lf50', 'lf100'):
                if k in r:
                    row[f'eps_LF_{k[2:]}'] = r[k]['eps_LF']
                    row[f'eps_NLF_{k[2:]}'] = r[k]['eps_NLF']
            rows.append(row)
    st = pd.DataFrame(rows)
    cr = pd.DataFrame(crystals)
    st = st.merge(cr[['jid', 'Nv_A']], on='jid', how='left')
    ok = st['status'] == 'ok'
    st.loc[ok, 'hbar_wp'] = C.HBAR_WP_CONST * np.sqrt(st.loc[ok, 'Nv_A'] / st.loc[ok, 'volume'])
    st.loc[ok, 'Y'] = np.log(st.loc[ok, 'eps'] - 1)
    st.loc[ok, 'X'] = np.log(st.loc[ok, 'Eg_fund'].clip(lower=1e-6))
    st.loc[ok, 'Xd'] = np.log(st.loc[ok, 'Eg_dir'].clip(lower=1e-6))
    st.loc[ok, 'Z'] = st.loc[ok, 'Y'] - 2 * np.log(st.loc[ok, 'hbar_wp'])
    return st, cr


# ------------------------------------------------------------------ estimators
def fe_slope(groups, ycol, xcol):
    """Within (fixed-effects) slope over a list of per-crystal frames."""
    num = den = 0.0
    for g in groups:
        x = g[xcol].values; y = g[ycol].values
        xc = x - x.mean(); num += float(xc @ (y - y.mean())); den += float(xc @ xc)
    return num / den if den > 0 else np.nan


def ols_slope(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    xc = x - x.mean()
    return float(xc @ (y - y.mean()) / (xc @ xc))


def fd_origin(dx, dy):
    dx = np.asarray(dx, float); dy = np.asarray(dy, float)
    return float(dx @ dy / (dx @ dx))


def build_panels(st, cr):
    inc = cr[cr['complete'] & ~cr['excluded']]['jid'].tolist()
    ok = st[(st['status'] == 'ok') & st['jid'].isin(inc)]
    hyd = ok[(ok['level'] == 'TB09') & (ok['kind'] == 'h') & ok['state'].str.startswith('tb09_')]
    P = {}
    for j in inc:
        h = hyd[hyd['jid'] == j].sort_values('pct')
        if len(h) != 7:
            continue
        P[j] = {'hyd': h}
        b = ok[(ok['jid'] == j) & ok['state'].isin(['tb09_b-2.0', 'tb09_h+0.0', 'tb09_b+2.0'])]
        P[j]['biax'] = b if len(b) == 3 else None
        sc = ok[(ok['jid'] == j) & ok['state'].isin(['tb09sc_h-2.0', 'tb09_h+0.0', 'tb09sc_h+2.0'])]
        P[j]['scc'] = sc if len(sc) == 3 else None
        P[j]['fix3'] = h[h['pct'].isin([-2.0, 0.0, 2.0])]
        pb = ok[(ok['jid'] == j) & (ok['state'] == 'pbe_h+0.0')]
        P[j]['pbe'] = pb.iloc[0] if (len(pb) == 1 and pb.iloc[0]['Eg_fund'] > C.METAL_GAP) else None
        P[j]['t0'] = h[h['pct'] == 0.0].iloc[0]
        lf = ok[(ok['jid'] == j) & ok['state'].str.startswith('lf_')].sort_values('pct')
        P[j]['lf'] = lf if (len(lf) == 3 and 'eps_LF_50' in lf and lf['eps_LF_50'].notna().all()) else None
    return P


def stats(P, jids):
    """All A-36 statistics for one (re)sample of crystals (list may contain repeats)."""
    out = {}
    H = [P[j]['hyd'] for j in jids]
    out['beta_strain'] = fe_slope(H, 'Y', 'X')
    out['beta_strain_Z'] = fe_slope(H, 'Z', 'X')
    out['beta_strain_dir'] = fe_slope(H, 'Y', 'Xd')
    out['beta_strain_Z_dir'] = fe_slope(H, 'Z', 'Xd')
    t0 = pd.DataFrame([P[j]['t0'] for j in jids])
    out['beta_B'] = ols_slope(t0['X'], t0['Y'])
    out['beta_B_Z'] = ols_slope(t0['X'], t0['Z'])
    out['beta_B_dir'] = ols_slope(t0['Xd'], t0['Y'])
    out['beta_B_Z_dir'] = ols_slope(t0['Xd'], t0['Z'])
    jp = [j for j in jids if P[j]['pbe'] is not None]
    pb = pd.DataFrame([P[j]['pbe'] for j in jp]); tp = pd.DataFrame([P[j]['t0'] for j in jp])
    out['beta_B_PBE'] = ols_slope(pb['X'], pb['Y']) if len(jp) > 2 else np.nan
    out['beta_B_TB09_on_PBE_set'] = ols_slope(tp['X'], tp['Y']) if len(jp) > 2 else np.nan
    out['beta_swap'] = fd_origin(tp['X'].values - pb['X'].values, tp['Y'].values - pb['Y'].values) if jp else np.nan
    out['beta_swap_dir'] = fd_origin(tp['Xd'].values - pb['Xd'].values, tp['Y'].values - pb['Y'].values) if jp else np.nan
    out['delta'] = out['beta_strain'] - out['beta_B']
    out['delta_Z'] = out['beta_strain_Z'] - out['beta_B_Z']
    out['ratio'] = out['beta_strain'] / out['beta_B']
    out['ratio_Z'] = out['beta_strain_Z'] / out['beta_B_Z']
    out['delta_dir'] = out['beta_strain_dir'] - out['beta_B_dir']
    out['delta_Z_dir'] = out['beta_strain_Z_dir'] - out['beta_B_Z_dir']
    out['strain_minus_swap'] = out['beta_strain'] - out['beta_swap']
    out['strainZ_minus_swap'] = out['beta_strain_Z'] - out['beta_swap']
    out['swap_over_B'] = out['beta_swap'] / out['beta_B_TB09_on_PBE_set']
    out['delta_swap'] = out['beta_swap'] - out['beta_B_TB09_on_PBE_set']
    out['delta_swap_PBEbetween'] = out['beta_swap'] - out['beta_B_PBE']
    jb = [j for j in jids if P[j]['biax'] is not None]
    out['beta_biax'] = fe_slope([P[j]['biax'] for j in jb], 'Y', 'X') if jb else np.nan
    out['beta_biax_Z'] = fe_slope([P[j]['biax'] for j in jb], 'Z', 'X') if jb else np.nan
    js = [j for j in jids if P[j]['scc'] is not None]
    out['beta_scc3'] = fe_slope([P[j]['scc'] for j in js], 'Y', 'X') if js else np.nan
    out['beta_fix3_on_scc_set'] = fe_slope([P[j]['fix3'] for j in js], 'Y', 'X') if js else np.nan
    out['scc_minus_fix3'] = out['beta_scc3'] - out['beta_fix3_on_scc_set']
    out['beta_scc3_Z'] = fe_slope([P[j]['scc'] for j in js], 'Z', 'X') if js else np.nan
    out['beta_fix3_Z_on_scc_set'] = fe_slope([P[j]['fix3'] for j in js], 'Z', 'X') if js else np.nan
    return out


def lf_stats(P, jids):
    out = {}
    L = [P[j]['lf'].assign(YL=lambda d: np.log(d['eps_LF_50'] - 1), YN=lambda d: np.log(d['eps_NLF_50'] - 1))
         for j in jids]
    out['beta_IPA_lf3'] = fe_slope(L, 'YN', 'X')
    out['beta_LF_lf3'] = fe_slope(L, 'YL', 'X')
    out['LF_minus_IPA'] = out['beta_LF_lf3'] - out['beta_IPA_lf3']
    out['beta_IPA_lf3_Z'] = fe_slope([d.assign(ZN=d['YN'] - 2 * np.log(d['hbar_wp'])) for d in L], 'ZN', 'X')
    out['beta_LF_lf3_Z'] = fe_slope([d.assign(ZL=d['YL'] - 2 * np.log(d['hbar_wp'])) for d in L], 'ZL', 'X')
    out['mean_ratio_LF_IPA_0'] = float(np.mean([d.loc[d['pct'] == 0, 'eps_LF_50'].iloc[0] /
                                                d.loc[d['pct'] == 0, 'eps_NLF_50'].iloc[0] for d in L]))
    return out


def boot(fn, P, jids, seed_tag):
    rng = np.random.default_rng(RNG_SEED + [zlib.crc32(seed_tag.encode())])
    point = fn(P, jids)
    draws = {k: [] for k in point}
    n = len(jids)
    for _ in range(N_BOOT):
        smp = [jids[i] for i in rng.integers(0, n, n)]
        try:
            r = fn(P, smp)
        except Exception:
            continue
        for k in point:
            draws[k].append(r.get(k, np.nan))
    res = []
    for k, v in point.items():
        d = np.asarray(draws[k], float); d = d[np.isfinite(d)]
        lo, hi = (np.percentile(d, [2.5, 97.5]) if len(d) else (np.nan, np.nan))
        p = 2 * min((d <= 0).mean(), (d >= 0).mean()) if len(d) else np.nan
        res.append({'statistic': k, 'estimate': v, 'ci_lo': lo, 'ci_hi': hi, 'boot_se': d.std(ddof=1) if len(d) > 1 else np.nan,
                    'p_boot_two_sided_zero': min(1.0, p), 'n_valid_draws': len(d)})
    return pd.DataFrame(res)


def verdict(est, lo, hi, p_holm):
    if lo > -MARGIN and hi < MARGIN:
        return 'equivalent within +/-0.15'
    if (lo > 0 or hi < 0) and abs(est) >= MARGIN and p_holm < 0.05:
        return 'meaningfully different (|d|>=0.15)'
    if (lo > 0 or hi < 0) and abs(est) < MARGIN:
        return 'different but below the 0.15 margin'
    if (lo > 0 or hi < 0):
        return 'different (Holm p >= 0.05: inconclusive by multiplicity)'
    return 'inconclusive'


def main():
    os.makedirs(AN, exist_ok=True)
    st, cr = collect()
    st.to_csv(os.path.join(AN, 'states.csv'), index=False)
    P = build_panels(st, cr)
    jids = sorted(P)
    cr['in_primary_analysis'] = cr['jid'].isin(jids)
    cr['pbe_valid'] = cr['jid'].map(lambda j: P[j]['pbe'] is not None if j in P else False)
    # per-crystal slopes
    pc = []
    for j in jids:
        h = P[j]['hyd']
        r = {'jid': j, 'beta_i': ols_slope(h['X'], h['Y']), 'beta_i_Z': ols_slope(h['X'], h['Z']),
             'beta_i_dir': ols_slope(h['Xd'], h['Y']), 'dlnEg_dstrain': ols_slope(h['pct'] / 100, h['X']),
             'dlnEgdir_dstrain': ols_slope(h['pct'] / 100, h['Xd']), 'dY_dstrain': ols_slope(h['pct'] / 100, h['Y']),
             'range_X': h['X'].max() - h['X'].min(), 'SXX_within': float(((h['X'] - h['X'].mean()) ** 2).sum()),
             'R2_YX': float(np.corrcoef(h['X'], h['Y'])[0, 1] ** 2),
             'Eg0': P[j]['t0']['Eg_fund'], 'Egdir0': P[j]['t0']['Eg_dir'], 'eps0': P[j]['t0']['eps'],
             'Eg0_PBE': P[j]['pbe']['Eg_fund'] if P[j]['pbe'] is not None else np.nan,
             'eps0_PBE': P[j]['pbe']['eps'] if P[j]['pbe'] is not None else np.nan}
        pc.append(r)
    pc = pd.DataFrame(pc).merge(cr, on='jid', how='left')
    pc.to_csv(os.path.join(AN, 'per_crystal.csv'), index=False)
    cr.to_csv(os.path.join(AN, 'crystals.csv'), index=False)
    B = boot(stats, P, jids, 'primary')
    # Holm over the two co-primary contrasts
    co = B.set_index('statistic').loc[['delta', 'delta_Z'], 'p_boot_two_sided_zero'].sort_values()
    holm = {}
    m = len(co)
    run = 0
    for k, (name, p) in enumerate(co.items()):
        run = max(run, min(1, (m - k) * p)); holm[name] = run
    B['p_holm_coprimary'] = B['statistic'].map(holm)
    rules = {}
    for k in ['delta', 'delta_Z', 'strain_minus_swap', 'strainZ_minus_swap', 'delta_dir', 'delta_Z_dir',
              'scc_minus_fix3', 'delta_swap']:
        r = B.set_index('statistic').loc[k]
        ph = holm.get(k, r['p_boot_two_sided_zero'])
        rules[k] = verdict(r['estimate'], r['ci_lo'], r['ci_hi'], ph)
    B['verdict'] = B['statistic'].map(rules).fillna('')
    B.insert(1, 'n_crystals', len(jids))
    B['n_crystals_pbe'] = int(cr['pbe_valid'].sum())
    B.to_csv(os.path.join(AN, 'estimands.csv'), index=False)
    # leave-one-crystal-out influence on the two co-primaries
    loo = [{'left_out': j, **{k: v for k, v in stats(P, [x for x in jids if x != j]).items()
                               if k in ('beta_strain', 'beta_strain_Z', 'delta', 'delta_Z')}} for j in jids]
    pd.DataFrame(loo).to_csv(os.path.join(AN, 'leave_one_out.csv'), index=False)
    # by group (descriptive)
    grp = []
    for g in ['L', 'N']:
        jj = [j for j in jids if cr.set_index('jid').loc[j, 'group'] == g]
        if len(jj) >= 5:
            bb = boot(stats, P, jj, f'group_{g}')
            bb.insert(0, 'group', g); bb.insert(1, 'n_crystals', len(jj)); grp.append(bb)
    if grp:
        pd.concat(grp).to_csv(os.path.join(AN, 'estimands_by_group.csv'), index=False)
    # local fields
    jl = [j for j in jids if P[j]['lf'] is not None]
    if len(jl) >= 3:
        BL = boot(lf_stats, P, jl, 'lf')
        BL.insert(1, 'n_crystals', len(jl))
        r = BL.set_index('statistic').loc['LF_minus_IPA']
        BL['verdict'] = np.where(BL['statistic'] == 'LF_minus_IPA',
                                 verdict(r['estimate'], r['ci_lo'], r['ci_hi'], r['p_boot_two_sided_zero']), '')
        BL.to_csv(os.path.join(AN, 'local_fields.csv'), index=False)
    print(B[['statistic', 'n_crystals', 'estimate', 'ci_lo', 'ci_hi', 'verdict']].to_string())


if __name__ == '__main__':
    main()
