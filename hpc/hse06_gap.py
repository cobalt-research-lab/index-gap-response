"""HSE06 band gaps (non-self-consistent on PBE orbitals; set SCF=1 for self-consistent) at hydrostatic strains."""
import json, os, sys
sys.path.insert(0, 'scripts/strain')
import common as C
from gpaw import GPAW, PW, FermiDirac
from gpaw.hybrids.eigenvalues import non_self_consistent_eigenvalues
jid, strains = sys.argv[1], [float(x) for x in sys.argv[2:]] or [-2.0, 0.0, 2.0]
out = os.environ.get('OUTDIR', 'results/revision/strain/hse06'); os.makedirs(out, exist_ok=True)
a0 = C.atoms_from_record(C.load_pool()[jid])
mesh = C.kmesh(a0, float(os.environ.get('KD_HSE', 3.0)))
for s in strains:
    a = C.strained(a0, 'h', s)
    a.calc = GPAW(mode=PW(C.ECUT_PW), xc='PBE', kpts={'size': mesh, 'gamma': True}, occupations=FermiDirac(C.FD_WIDTH),
                  symmetry={'tolerance': C.SYM_TOL}, txt=f'{out}/{jid}_h{s:+.1f}_pbe.txt')
    a.get_potential_energy(); a.calc.write(f'{out}/{jid}_h{s:+.1f}.gpw', mode='all')
    e_pbe, v_pbe, v_hse = non_self_consistent_eigenvalues(f'{out}/{jid}_h{s:+.1f}.gpw', 'HSE06')
    e = e_pbe - v_pbe + v_hse            # (spin, k, band)
    nocc = int(round(a.calc.get_number_of_electrons() / 2))
    vbm, cbm = e[:, :, nocc - 1].max(), e[:, :, nocc].min()
    direct = (e[:, :, nocc] - e[:, :, nocc - 1]).min()
    json.dump({'jid': jid, 'pct': s, 'mesh': list(mesh), 'Eg_fund_HSE06': float(cbm - vbm), 'Eg_dir_HSE06': float(direct)},
              open(f'{out}/{jid}_h{s:+.1f}.json', 'w'), indent=1)
    os.remove(f'{out}/{jid}_h{s:+.1f}.gpw')
