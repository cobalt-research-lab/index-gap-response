"""Run all A-36 states for one crystal with GPAW (checkpointed: one JSON per state, finished states are skipped).

Usage: python scripts/strain/run_crystal.py JVASP-ID [--outdir DIR] [--only tb09ladder,...] [--lf]

States, in execution order (A-36 §4.6):
  tb09_ladder  TB09 SCF at 0 % with self-consistent c (-> c0), k-ladder for eps_inf; the chosen mesh entry is tb09_h+0.0
  tb09_h-3.0   metallization check first, then +3, -2, +2, -1, +1 (TB09, c fixed at c0)
  tb09_b-2.0, tb09_b+2.0  biaxial (c fixed at c0)
  pbe_ladder   PBE SCF at 0 % and k-ladder starting at the TB09 mesh (-> pbe_h+0.0)
  tb09sc_h-2.0, tb09sc_h+2.0  self-consistent c (sensitivity)
With --lf: local-field benchmark states lf_h-2.0, lf_h+0.0, lf_h+2.0 (TB09, c0, chosen mesh, IPA and RPA eps).
"""
import argparse
import json
import os
import sys
import time
import traceback

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

from ase.dft.bandgap import bandgap  # noqa: E402
from gpaw import PW, FermiDirac, Mixer, KohnShamConvergenceError  # noqa: E402
# post hoc fix P-1 (LOG.md): force the legacy calculator for every functional; gpaw.GPAW returns the new
# ASECalculator for PBE, which has no .scf/.hamiltonian and crashed after every PBE SCF.
from gpaw.calculator import GPAW  # noqa: E402
from gpaw.response.df import DielectricFunction  # noqa: E402


def xc_spec(level, c=None):
    if level == 'PBE':
        return 'PBE'
    d = {'name': 'TB09', 'stencil': 1}
    if c is not None:
        d['c'] = float(c)
    return d


def scf(atoms, level, c, mesh, logdir, tag):
    """Ground state; tries the primary then the fallback mixer. Returns (calc, info) or (None, info)."""
    info = {'scf_mesh': list(mesh), 'attempts': []}
    for im, mx in enumerate(C.MIXERS):
        t0 = time.time()
        a = atoms.copy()
        calc = GPAW(mode=PW(C.ECUT_PW), xc=xc_spec(level, c), kpts={'size': mesh, 'gamma': True},
                    occupations=FermiDirac(C.FD_WIDTH), mixer=Mixer(*mx), maxiter=C.MAXITER,
                    symmetry={'tolerance': C.SYM_TOL},
                    convergence={'bands': 'occupied', 'density': C.DENS_CONV},
                    txt=os.path.join(logdir, f'{tag}_scf{im}.txt'))
        a.calc = calc
        try:
            a.get_potential_energy()
            ok = True
        except KohnShamConvergenceError:
            ok = False
        except (AssertionError, FloatingPointError, ValueError, np.linalg.LinAlgError):
            ok = False      # post hoc fix P-2: divergent SCF (e.g. occupation root-finder assertion) -> next mixer
        scf_obj = getattr(calc, 'scf', None)
        info['attempts'].append({'mixer': list(mx), 'converged': ok, 'niter': int(scf_obj.niter) if scf_obj is not None and scf_obj.niter is not None else None,
                                 't_s': time.time() - t0})
        if ok:
            info['n_electrons'] = float(calc.get_number_of_electrons())
            if level == 'TB09':
                info['tb09_c'] = float(calc.hamiltonian.xc.c)
                calc.parameters['xc'] = xc_spec('TB09', info['tb09_c'])   # freeze c for the non-SCF step
            return calc, info
    return None, info


def nscf_eps(calc, mesh, nb, logdir, tag, lf_ecuts=()):
    """Fixed-density bands on `mesh`, fundamental/direct gap on the mesh, IPA eps (x,y,z) and optional RPA-LF eps."""
    t0 = time.time()
    nc = calc.fixed_density(kpts={'size': mesh, 'gamma': True}, nbands=nb + max(4, nb // 8),
                            convergence={'bands': nb}, txt=os.path.join(logdir, f'{tag}_nscf.txt'))
    g, p1, p2 = bandgap(nc, direct=False, output=None)
    gd, q1, q2 = bandgap(nc, direct=True, output=None)
    t1 = time.time()
    out = {'mesh': list(mesh), 'nbands': nb, 'Eg_fund': float(g), 'Eg_dir': float(gd),
           'nibzk': int(len(nc.get_ibz_k_points())), 't_nscf_s': t1 - t0}
    df = DielectricFunction(calc=nc, frequencies={'type': 'nonlinear', 'domega0': C.DOMEGA0}, ecut=C.IPA_ECUT,
                            nbands=nb, intraband=False, hilbert=True, eta=C.ETA,
                            txt=os.path.join(logdir, f'{tag}_df.txt'))
    eps, e2, e1 = [], [], []
    for d in 'xyz':
        mdf = df.get_inverse_dielectric_function(direction=d).macroscopic_dielectric_function()
        w, e0_w, _ = mdf.arrays
        eps.append(float(np.real(mdf.static_limit[0])))
        e2.append(np.imag(e0_w)); e1.append(np.real(e0_w))
    out['eps_xyz'] = eps
    out['eps'] = float(np.mean(eps))
    out['t_df_s'] = time.time() - t1
    spec = {'w': np.asarray(w, np.float32), 'eps2': np.mean(e2, 0).astype(np.float32),
            'eps1': np.mean(e1, 0).astype(np.float32)}
    for ec in lf_ecuts:
        t2 = time.time()
        dfl = DielectricFunction(calc=nc, frequencies=[0.0], ecut=ec, nbands=nb, intraband=False, hilbert=False,
                                 eta=C.ETA, txt=os.path.join(logdir, f'{tag}_dflf{int(ec)}.txt'))
        lf, nlf = [], []
        for d in 'xyz':
            m = dfl.get_inverse_dielectric_function(direction=d).macroscopic_dielectric_function().static_limit
            nlf.append(float(np.real(m[0]))); lf.append(float(np.real(m[1])))
        out[f'lf{int(ec)}'] = {'eps_LF_xyz': lf, 'eps_LF': float(np.mean(lf)), 'eps_NLF_xyz': nlf,
                               'eps_NLF': float(np.mean(nlf)), 't_s': time.time() - t2}
    return out, spec


class Crystal:
    def __init__(self, jid, outdir, pool):
        self.jid = jid
        self.dir = os.path.join(outdir, jid)
        self.logdir = os.path.join(self.dir, 'logs')
        os.makedirs(self.logdir, exist_ok=True)
        self.atoms0 = C.atoms_from_record(pool[jid])

    def path(self, state):
        return os.path.join(self.dir, f'{state}.json')

    def done(self, state):
        p = self.path(state)
        return json.load(open(p)) if os.path.exists(p) else None

    def save(self, state, res, spec=None):
        res.update({'jid': self.jid, 'state': state, 'finished_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())})
        if spec is not None:
            np.savez_compressed(os.path.join(self.dir, f'spec_{state}.npz'), **spec)
        C.write_json_atomic(self.path(state), res)
        return res

    def ladder(self, level, start_density=None):
        state = f'{level.lower()}_ladder'
        r = self.done(state)
        if r:
            return r
        t0 = time.time()
        a = self.atoms0
        scf_mesh = C.kmesh(a, C.KD_SCF)
        calc, info = scf(a, level, None, scf_mesh, self.logdir, state)
        res = {'level': level, 'kind': 'h', 'pct': 0.0, 'volume': a.get_volume(), 'scf': info, 'ladder': []}
        if calc is None:
            res['status'] = 'scf_failed'
            return self.save(state, res)
        nocc = int(round(info['n_electrons'] / 2))
        nb = (1 + C.EMPTY_FACTOR) * nocc
        res.update({'n_occ': nocc, 'nbands': nb, 'scf_mesh': list(scf_mesh)})
        dens = [d for d in C.KD_LADDER if start_density is None or d >= start_density - 1e-9]
        meshes = []
        for d in dens:
            m = C.kmesh(a, d)
            if not meshes or m != meshes[-1][1]:
                meshes.append((d, m))
        specs = []
        chosen = None
        for i, (d, m) in enumerate(meshes):
            o, sp = nscf_eps(calc, m, nb, self.logdir, f'{state}_k{i}')
            o['density'] = d
            res['ladder'].append(o); specs.append(sp)
            C.write_json_atomic(self.path(state) + '.partial', res)
            if i > 0 and abs(res['ladder'][i]['eps'] - res['ladder'][i - 1]['eps']) < C.KCONV_TOL:
                chosen = i - 1
                break
        res['k_converged'] = chosen is not None
        if chosen is None:
            chosen = len(meshes) - 1
        res['chosen'] = chosen
        res['status'] = 'ok'
        res['t_total_s'] = time.time() - t0
        if os.path.exists(self.path(state) + '.partial'):
            os.remove(self.path(state) + '.partial')
        self.save(state, res)
        # the 0 % state is the chosen ladder entry
        s0 = dict(res['ladder'][chosen])
        s0.update({'level': level, 'kind': 'h', 'pct': 0.0, 'volume': a.get_volume(), 'status': 'ok',
                   'tb09_c': info.get('tb09_c'), 'c_mode': 'scf' if level == 'TB09' else None,
                   'scf': info, 'from_ladder': True})
        self.save(f'{level.lower()}_h+0.0', s0, specs[chosen])
        return res

    def state(self, level, kind, pct, c, mesh, nb, cmode, lf_ecuts=(), prefix=None):
        state = prefix or C.state_name(level.lower() if cmode != 'scf' else 'tb09sc', kind, pct)
        r = self.done(state)
        if r:
            return r
        t0 = time.time()
        a = C.strained(self.atoms0, kind, pct)
        scf_mesh = C.kmesh(self.atoms0, C.KD_SCF)    # integer meshes fixed at the 0 % geometry
        calc, info = scf(a, level, c if cmode == 'fixed' else None, scf_mesh, self.logdir, state)
        res = {'level': level, 'kind': kind, 'pct': pct, 'volume': a.get_volume(), 'c_mode': cmode, 'scf': info}
        if calc is None:
            res['status'] = 'scf_failed'
            return self.save(state, res)
        o, sp = nscf_eps(calc, mesh, nb, self.logdir, state, lf_ecuts)
        res.update(o)
        res['tb09_c'] = info.get('tb09_c')
        res['status'] = 'ok'
        res['t_total_s'] = time.time() - t0
        return self.save(state, res, sp)


def progress_note(jid, state):
    try:
        import progress_strain
        progress_strain.update(f'{jid} {state}')
    except Exception:
        pass


def run_primary(cr):
    jid = cr.jid
    lad = cr.ladder('TB09'); progress_note(jid, 'tb09_ladder')
    if lad.get('status') != 'ok':
        C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED.json'), {'jid': jid, 'reason': 'TB09 SCF failed at 0 %'})
        return
    c0 = lad['scf']['tb09_c']; mesh = lad['ladder'][lad['chosen']]['mesh']; nb = lad['nbands']
    for p in [-3.0, 3.0, -2.0, 2.0, -1.0, 1.0]:
        r = cr.state('TB09', 'h', p, c0, mesh, nb, 'fixed'); progress_note(jid, r['state'])
        if r.get('status') != 'ok':
            C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED.json'),
                                {'jid': jid, 'reason': f'TB09 SCF failed at {p:+.1f} % hydrostatic'})
            return
        if r['Eg_fund'] <= C.METAL_GAP:
            C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED.json'),
                                {'jid': jid, 'reason': f'metallization: TB09 fundamental gap {r["Eg_fund"]:.3f} eV '
                                                       f'<= {C.METAL_GAP} eV at {p:+.1f} % hydrostatic'})
            return
    for p in C.BIAX:
        r = cr.state('TB09', 'b', p, c0, mesh, nb, 'fixed'); progress_note(jid, r['state'])
    pl = cr.ladder('PBE', start_density=lad['ladder'][lad['chosen']]['density']); progress_note(jid, 'pbe_ladder')
    for p in C.SCC:
        r = cr.state('TB09', 'h', p, None, mesh, nb, 'scf'); progress_note(jid, r['state'])
    C.write_json_atomic(os.path.join(cr.dir, 'COMPLETE.json'), {'jid': jid})


def run_lf(cr, ecut_check=False):
    lad = cr.done('tb09_ladder')
    if not lad or lad.get('status') != 'ok':
        raise SystemExit(f'{cr.jid}: no primary TB09 ladder; LF benchmark needs it')
    c0 = lad['scf']['tb09_c']; mesh = lad['ladder'][lad['chosen']]['mesh']; nb = lad['nbands']
    for p in C.LF_STATES:
        ecs = (C.LF_ECUT, C.LF_ECUT_CHECK) if (ecut_check and p == 0.0) else (C.LF_ECUT,)
        cr.state('TB09', 'h', p, c0, mesh, nb, 'fixed', lf_ecuts=ecs, prefix=f'lf_h{p:+.1f}')
        try:
            import progress_strain
            progress_strain.update_lf(f'{cr.jid} lf_h{p:+.1f}')
        except Exception:
            pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('jid')
    ap.add_argument('--outdir', default=C.RUNDIR)
    ap.add_argument('--lf', action='store_true')
    ap.add_argument('--lf-ecut-check', action='store_true')
    ap.add_argument('--only', default='')
    args = ap.parse_args()
    pool = C.load_pool()
    cr = Crystal(args.jid, args.outdir, pool)
    try:
        if args.lf:
            run_lf(cr, args.lf_ecut_check)
        elif args.only == 'tb09ladder':
            cr.ladder('TB09')
        else:
            run_primary(cr)
    except Exception:
        C.write_json_atomic(os.path.join(cr.dir, f'ERROR_{"lf" if args.lf else "primary"}.json'),
                            {'jid': args.jid, 'traceback': traceback.format_exc()})
        raise


if __name__ == '__main__':
    main()
