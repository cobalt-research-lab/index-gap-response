"""Shared settings and helpers for the A-36 strain study (research/AMENDMENT_A36_strain_design.md).

Every numerical setting used by the production scripts lives here so that the frozen design and the code agree.
"""
import gzip
import json
import math
import os
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUTDIR = os.path.join(ROOT, 'results/revision/strain')
RUNDIR = os.path.join(OUTDIR, 'runs')
POOL = os.path.join(OUTDIR, 'inputs/pool_structures.json.gz')
SAMPLE = os.path.join(OUTDIR, 'inputs/sample_A36.csv')
PROGRESS_DIR = os.path.join(ROOT, 'review/progress.d')

# ---- frozen numerical settings (A-36 §4) ----
ECUT_PW = 500.0                     # eV, plane-wave cutoff, all crystals, all states, both functionals
KD_SCF = 4.0                        # k-points per inverse Angstrom (2*pi convention) for every SCF
KD_LADDER = [4.0, 5.5, 7.0, 8.5, 10.0, 12.0]   # nscf densities tried for the eps_inf convergence ladder
KCONV_TOL = 0.02                    # |eps(M_k) - eps(M_k+1)| < 0.02 selects M_k
EMPTY_FACTOR = 3                    # empty bands = 3 x occupied bands -> nbands = 4 x n_occ
ETA = 0.1                           # eV, broadening (= JARVIS/VASP CSHIFT)
DOMEGA0 = 0.02                      # eV, GPAW nonlinear frequency grid start spacing
IPA_ECUT = 5.0                      # eV; IPA uses only the G=0 head (value of ecut irrelevant for eps_NLF)
LF_ECUT = 50.0                      # eV, local-field (RPA) benchmark cutoff (A-36 §7)
LF_ECUT_CHECK = 100.0               # eV, convergence check on 3 crystals at 0 %
FD_WIDTH = 0.001                    # eV, Fermi-Dirac width
MIXERS = [(0.1, 5, 50.0), (0.05, 5, 100.0)]   # primary, fallback (density mixer beta, nmaxold, weight)
MAXITER = 300
DENS_CONV = 1e-6
METAL_GAP = 0.1                     # eV; TB09 fundamental gap <= this at any hydrostatic state -> excluded
HYDRO = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]   # % linear strain
BIAX = [-2.0, 2.0]                  # % in-plane (Cartesian x,y of the JARVIS frame), eps_zz = 0, clamped ions
SCC = [-2.0, 2.0]                   # % hydrostatic states rerun with self-consistent c (sensitivity)
LF_STATES = [-2.0, 0.0, 2.0]        # % hydrostatic, local-field benchmark
SYM_TOL = 1e-5                      # GPAW symmetry tolerance (scaled positions); symmorphic operations only
SYMPREC = 1e-3                      # Angstrom, spglib tolerance for structure refinement
HBAR_WP_CONST = 37.132766           # eV A^1.5 (src/pennresp/constants.py, A-26)


def load_pool():
    with gzip.open(POOL, 'rt') as f:
        return json.load(f)


def atoms_from_record(rec, symmetrize=True):
    from ase import Atoms
    cell = np.array(rec['lattice_mat'], float)
    pos = np.array(rec['coords'], float)
    if rec['cartesian']:
        a = Atoms(rec['elements'], positions=pos, cell=cell, pbc=True)
    else:
        a = Atoms(rec['elements'], scaled_positions=pos, cell=cell, pbc=True)
    if symmetrize:
        # JARVIS coordinates are rounded, so GPAW (tolerance 1e-7) misses most symmetry operations. Refine cell and
        # positions to the exact space group found by spglib at SYMPREC (orientation kept; A-36 §4.1).
        from ase.spacegroup.symmetrize import refine_symmetry
        refine_symmetry(a, symprec=SYMPREC, verbose=False)
        # GPAW response code needs symmorphic operations; put the origin on the atom that maximises their number
        best = (n_symmorphic(a), -1)
        for i in range(len(a)):
            b = a.copy()
            b.translate(-a.positions[i]); b.wrap(eps=1e-9)
            best = max(best, (n_symmorphic(b), -i - 2))
        if best[1] != -1:
            i = -best[1] - 2
            a.translate(-a.positions[i].copy()); a.wrap(eps=1e-9)
        symmetrize_exact(a)
    return a


def symmetrize_exact(atoms):
    """Project scaled positions onto the symmorphic group found by GPAW at SYM_TOL (group average), so that the
    response code's 1e-6 atom-mapping check holds. Changes positions by < SYM_TOL."""
    from gpaw.symmetry import Symmetry
    sp = atoms.get_scaled_positions(wrap=False)
    s = Symmetry(atoms.numbers, atoms.cell.array, tolerance=SYM_TOL, symmorphic=True)
    s.analyze(sp)
    acc = np.zeros_like(sp)
    for U, amap in zip(s.op_scc, s.a_sa):
        img = sp @ U                    # image of atom a lands on atom amap[a]
        d = img - sp[amap]
        d -= np.round(d)
        acc[amap] += d
    new = sp + acc / len(s.op_scc)
    atoms.set_scaled_positions(new)
    s2 = Symmetry(atoms.numbers, atoms.cell.array, tolerance=1e-10, symmorphic=True)
    s2.analyze(atoms.get_scaled_positions(wrap=False))
    if len(s2.op_scc) != len(s.op_scc):
        raise RuntimeError(f'exact symmetrization failed: {len(s2.op_scc)} vs {len(s.op_scc)} operations')


def n_symmorphic(atoms):
    from gpaw.symmetry import Symmetry
    s = Symmetry(atoms.numbers, atoms.cell.array, tolerance=SYM_TOL, symmorphic=True)
    s.analyze(atoms.get_scaled_positions())
    return len(s.op_scc)


def spg_of(atoms, symprec=1e-5):
    import spglib
    return spglib.get_symmetry_dataset((atoms.cell.array, atoms.get_scaled_positions(), atoms.numbers),
                                       symprec=symprec).number


def strained(atoms, kind, pct):
    """Clamped-ion strain. kind 'h': hydrostatic, cell * (1 + s). kind 'b': biaxial, F = diag(1+s, 1+s, 1)."""
    a = atoms.copy()
    s = pct / 100.0
    if kind == 'h':
        F = np.eye(3) * (1 + s)
    elif kind == 'b':
        F = np.diag([1 + s, 1 + s, 1.0])
    else:
        raise ValueError(kind)
    a.set_cell(a.cell.array @ F.T, scale_atoms=True)
    return a


def kmesh(atoms, density):
    """Gamma-centred mesh N_i = max(1, ceil(density * |b_i|)), |b_i| with the 2*pi convention."""
    rc = atoms.cell.reciprocal() * 2 * math.pi
    return tuple(int(max(1, math.ceil(density * np.linalg.norm(b) - 1e-9))) for b in rc)


def state_name(level, kind, pct):
    return f'{level}_{kind}{pct:+.1f}'


def write_json_atomic(path, obj):
    tmp = f'{path}.{os.getpid()}.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1, default=float)
    os.replace(tmp, path)


def progress(name, stage, status, pct, note):
    os.makedirs(PROGRESS_DIR, exist_ok=True)
    write_json_atomic(os.path.join(PROGRESS_DIR, f'{name}.json'),
                      {'stage': stage, 'name': name_map(name), 'status': status, 'pct': int(round(pct)),
                       'note': note, 'updated_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())})


def name_map(n):
    return {'strain': 'Strain series (GPAW TB09, A-36)', 'rpa': 'Local-field RPA benchmark (A-36)',
            'hpc': 'HPC job scripts (no submission)'}.get(n, n)
