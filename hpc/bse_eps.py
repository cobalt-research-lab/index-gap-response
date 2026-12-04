"""BSE (TDHF-screened, Tamm-Dancoff) static eps_inf with GPAW on TB09 bands. Convergence knobs via env:
KD_BSE (k density, default 7), NV/NC (valence/conduction bands in the BSE window, default 4/4), ECUT_BSE (eV, 50).
Also writes RPA (same window) so the BSE-RPA correction can be added to the converged A-36 RPA/IPA values."""
import json, os, sys
import numpy as np
sys.path.insert(0, 'scripts/strain')
import common as C
from gpaw import GPAW, PW, FermiDirac, Mixer
from gpaw.response.bse import BSE
jid, strains = sys.argv[1], [float(x) for x in sys.argv[2:]] or [-2.0, 0.0, 2.0]
out = os.environ.get('OUTDIR', 'results/revision/strain/bse'); os.makedirs(out, exist_ok=True)
lad = json.load(open(f'results/revision/strain/runs/{jid}/tb09_ladder.json'))
c0 = lad['scf']['tb09_c']; nocc = lad['n_occ']
nv, nc = int(os.environ.get('NV', 4)), int(os.environ.get('NC', 4))
a0 = C.atoms_from_record(C.load_pool()[jid])
for s in strains:
    a = C.strained(a0, 'h', s)
    a.calc = GPAW(mode=PW(C.ECUT_PW), xc={'name': 'TB09', 'stencil': 1, 'c': c0}, kpts={'size': C.kmesh(a0, C.KD_SCF), 'gamma': True},
                  occupations=FermiDirac(C.FD_WIDTH), mixer=Mixer(*C.MIXERS[0]), symmetry={'tolerance': C.SYM_TOL},
                  txt=f'{out}/{jid}_h{s:+.1f}_scf.txt')
    a.get_potential_energy()
    mesh = C.kmesh(a0, float(os.environ.get('KD_BSE', 7.0)))
    nscf = a.calc.fixed_density(kpts={'size': mesh, 'gamma': True}, nbands=nocc + nc + 8, symmetry='off',
                                convergence={'bands': nocc + nc}, txt=f'{out}/{jid}_h{s:+.1f}_nscf.txt')
    gpw = f'{out}/{jid}_h{s:+.1f}.gpw'; nscf.write(gpw, mode='all')
    res = {'jid': jid, 'pct': s, 'mesh': list(mesh), 'nv': nv, 'nc': nc, 'c0': c0}
    for mode in ('RPA', 'BSE'):
        bse = BSE(gpw, ecut=float(os.environ.get('ECUT_BSE', 50)), valence_bands=range(nocc - nv, nocc),
                  conduction_bands=range(nocc, nocc + nc), eshift=0.0, nbands=nocc + 3 * nocc, mode=mode,
                  txt=f'{out}/{jid}_h{s:+.1f}_{mode}.txt')
        eps = []
        for d in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
            w, e = bse.get_dielectric_function(direction=d, eta=C.ETA, w_w=np.array([0.0, 0.01]), write_eig=None)
            eps.append(float(np.real(e[0])))
        res[f'eps_{mode}'] = float(np.mean(eps)); res[f'eps_{mode}_xyz'] = eps
    json.dump(res, open(f'{out}/{jid}_h{s:+.1f}.json', 'w'), indent=1)
    os.remove(gpw)
