"""Scheduler for the A-36 §7 local-field benchmark, separate from the strain driver (at most 3 single-threaded
GPAW processes, niced; never writes under results/revision/strain/).

Selection (A-36 §7): the first 15 crystals in run order (replacements for genuine exclusions appended in the order
they entered) that complete the primary set. Because the strain series will take days, the set is evaluated
eagerly (post hoc, see results/revision/rpa/LOG.md): crystals are taken in run order, skipping any crystal
excluded so far (strain EXCLUDED.json, or a provisional exclusion found here by the same frozen rules); if a member
is excluded later, the next crystal enters. The first 3 members get the 100 eV ecut check at 0 %.

Resumable: rerun the same command. Progress: review/progress.d/rpa.json (atomic write).
Usage: python scripts/rpa/driver_rpa.py [--ncores 3]
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts', 'strain'))
import common as C  # noqa: E402

import pandas as pd  # noqa: E402

PY = os.path.join(ROOT, '.gpaw_env/venv/bin/python')
WORKER = os.path.join(ROOT, 'scripts/rpa/run_lf.py')
RPA = os.path.join(ROOT, 'results/revision/rpa')
RUNS = os.path.join(RPA, 'runs')
LOG = os.path.join(RPA, 'driver_rpa_log.jsonl')
PROG = os.path.join(ROOT, 'review/progress.d/rpa.json')
N_LF, N_CHECK, MAX_TRIES = 15, 3, 2


def log(**kw):
    kw['utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    with open(LOG, 'a') as f:
        f.write(json.dumps(kw) + '\n')


def progress(status, pct, note):
    tmp = PROG + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'stage': 4, 'name': 'Local-field RPA benchmark (15 crystals)', 'status': status,
                   'pct': int(round(pct)), 'note': note}, f)
    os.replace(tmp, PROG)   # atomic (same as mv)


def run_order():
    s = pd.read_csv(C.SAMPLE)
    order = list(s[s['role'] == 'sample'].sort_values('run_order')['jid'])
    lg = os.path.join(C.OUTDIR, 'driver_log.jsonl')
    if os.path.exists(lg):
        for line in open(lg):
            e = json.loads(line)
            # post hoc P-3 (strain LOG): replacements drawn for code errors are sensitivity-only, not primary
            if e.get('event') == 'replacement' and e.get('status') == 'excluded' and e['replacement'] not in order:
                order.append(e['replacement'])
    return order


def excluded(j):
    return (os.path.exists(os.path.join(C.RUNDIR, j, 'EXCLUDED.json')) or
            os.path.exists(os.path.join(RUNS, j, 'EXCLUDED_provisional.json')) or
            n_errors(j) >= MAX_TRIES)


def n_errors(j):
    return len(glob.glob(os.path.join(RUNS, j, 'ERROR_*.json')))


def done(j):
    return os.path.exists(os.path.join(RUNS, j, 'DONE.json'))


def has_check(j):
    for s in ('lf_h+0.0', 'lf_h+0.0_ecut100'):
        p = os.path.join(RUNS, j, f'{s}.json')
        if os.path.exists(p) and f'lf{int(C.LF_ECUT_CHECK)}' in json.load(open(p)):
            return True
    return False


def strain_ladder_pending(j):
    """True while the strain driver is running this crystal and its 0 % ladder is not yet written (wait for it)."""
    if os.path.exists(os.path.join(C.RUNDIR, j, 'tb09_ladder.json')):
        return False
    r = subprocess.run(['pgrep', '-f', f'run_crystal.py {re.escape(j)}( |$)'], capture_output=True, text=True)
    return bool(r.stdout.split())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ncores', type=int, default=3)
    args = ap.parse_args()
    os.makedirs(RUNS, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    running = {}   # jid -> (Popen, t0, check)
    t_start = time.time()
    log(event='start', ncores=args.ncores)
    while True:
        for j, (pr, t0, chk) in list(running.items()):
            if pr.poll() is not None:
                del running[j]
                log(event='finished', jid=j, rc=pr.returncode, wall_s=round(time.time() - t0), ecut_check=chk,
                    done=done(j), excluded=excluded(j))
        order = run_order()
        members = [j for j in order if not excluded(j)][:N_LF]
        n_done = sum(done(j) for j in members)
        n_excl = sum(excluded(j) for j in order[:order.index(members[-1]) + 1]) if members else 0
        todo = []
        for k, j in enumerate(members):
            chk = k < N_CHECK
            if j in running or (done(j) and (not chk or has_check(j))):
                continue
            if strain_ladder_pending(j):
                continue
            todo.append((j, chk))
        for j, chk in todo:
            if len(running) >= args.ncores:
                break
            os.makedirs(os.path.join(RUNS, j), exist_ok=True)
            out = open(os.path.join(RUNS, j, 'stdout.txt'), 'a')
            cmd = ['nice', '-n', '10', PY, WORKER, j] + (['--ecut-check'] if chk else [])
            running[j] = (subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT, env=env, cwd=ROOT),
                          time.time(), chk)
            log(event='dispatch', jid=j, rank=members.index(j) + 1, ecut_check=chk)
        finished = (len(members) == N_LF and n_done == N_LF and all(has_check(j) for j in members[:N_CHECK])
                    and not running)
        short = not running and not todo and len(members) < N_LF
        note = (f'{n_done}/{len(members)} crystals done, {n_excl} excluded before rank {len(members)}, '
                f'running: {" ".join(sorted(running)) or "none"}; wall {(time.time() - t_start) / 3600:.1f} h')
        if finished or short:
            progress('done', 100, note + ('' if finished else ' (fewer than 15 eligible crystals)'))
            log(event='all_done', members=members, short=short)
            break
        progress('running', 100 * n_done / N_LF, note)
        time.sleep(20)


if __name__ == '__main__':
    main()
