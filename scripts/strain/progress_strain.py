"""Progress-pane JSON for the strain stage (review/progress.d/strain.json) and the RPA stage (rpa.json)."""
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

PRIMARY_UNITS = ['tb09_ladder', 'tb09_h-3.0', 'tb09_h+3.0', 'tb09_h-2.0', 'tb09_h+2.0', 'tb09_h-1.0', 'tb09_h+1.0',
                 'tb09_b-2.0', 'tb09_b+2.0', 'pbe_ladder', 'tb09sc_h-2.0', 'tb09sc_h+2.0']
LF_UNITS = ['lf_h-2.0', 'lf_h+0.0', 'lf_h+2.0']
N_TARGET = 50
N_LF = 15


def counts():
    done = excl = comp = 0
    for d in glob.glob(os.path.join(C.RUNDIR, 'JVASP-*')):
        if os.path.exists(os.path.join(d, 'EXCLUDED.json')):
            excl += 1
            continue
        n = sum(os.path.exists(os.path.join(d, f'{u}.json')) for u in PRIMARY_UNITS)
        done += n
        comp += os.path.exists(os.path.join(d, 'COMPLETE.json'))
    return done, excl, comp


def update(note, status='running'):
    done, excl, comp = counts()
    pct = min(99, 100 * done / (N_TARGET * len(PRIMARY_UNITS)))
    C.progress('strain', 3, status, pct if status != 'done' else 100,
               f'last: {note}; {comp} crystals complete, {excl} excluded, {done}/{N_TARGET * len(PRIMARY_UNITS)} '
               f'primary states done')


def update_lf(note, status='running'):
    n = sum(os.path.exists(f) for d in glob.glob(os.path.join(C.RUNDIR, 'JVASP-*'))
            for f in [os.path.join(d, f'{u}.json') for u in LF_UNITS])
    C.progress('rpa', 4, status, 100 if status == 'done' else min(99, 100 * n / (N_LF * len(LF_UNITS))),
               f'last: {note}; {n}/{N_LF * len(LF_UNITS)} local-field states done')
