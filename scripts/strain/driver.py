"""A-36 production driver: runs the frozen sample with at most N single-threaded GPAW processes, replaces excluded
crystals from the ordered reserve of the same group (A-36 §3.4), then runs the local-field benchmark (A-36 §7).

Resumable: every state is a JSON file under results/revision/strain/runs/<JID>/, finished states are skipped.
Usage: python scripts/strain/driver.py [--ncores 7] [--no-lf]
"""
import argparse
import json
import os
import subprocess
import sys
import threading
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import progress_strain as P  # noqa: E402

PY = os.path.join(C.ROOT, '.gpaw_env/venv/bin/python')
RUNNER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'run_crystal.py')
LOG = os.path.join(C.OUTDIR, 'driver_log.jsonl')
MAX_REPLACEMENTS = {'L': 15, 'N': 10}
N_LF = 15
N_LF_ECUT_CHECK = 3
lock = threading.Lock()


def log(**kw):
    kw['utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    with lock, open(LOG, 'a') as f:
        f.write(json.dumps(kw) + '\n')


def alive(jid, lf=False):
    pat = f'run_crystal.py {jid}' + (' --lf' if lf else '')
    r = subprocess.run(['pgrep', '-f', pat], capture_output=True, text=True).stdout.split()
    return len(r) > 0


def status(jid):
    d = os.path.join(C.RUNDIR, jid)
    if os.path.exists(os.path.join(d, 'EXCLUDED.json')):
        return 'excluded'
    if os.path.exists(os.path.join(d, 'COMPLETE.json')):
        return 'complete'
    if os.path.exists(os.path.join(d, 'ERROR_primary.json')):
        return 'error'
    return 'pending'


def run(jid, extra=()):
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    t0 = time.time()
    os.makedirs(os.path.join(C.RUNDIR, jid), exist_ok=True)
    with open(os.path.join(C.RUNDIR, jid, f'stdout{"_lf" if extra else ""}.txt'), 'a') as out:
        rc = subprocess.run([PY, RUNNER, jid, *extra], stdout=out, stderr=subprocess.STDOUT, env=env,
                            cwd=C.ROOT).returncode
    log(event='finished', jid=jid, extra=list(extra), rc=rc, status=status(jid), wall_s=round(time.time() - t0))
    return rc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ncores', type=int, default=7)
    ap.add_argument('--no-lf', action='store_true')
    args = ap.parse_args()
    s = pd.read_csv(C.SAMPLE)
    samp = s[s['role'] == 'sample'].sort_values('run_order')
    reserve = {g: list(s[(s['group'] == g) & (s['role'] == 'reserve')].sort_values('rank_in_group')['jid'])
               for g in ['L', 'N']}
    group = dict(zip(s['jid'], s['group']))
    queue = list(samp['jid'])           # dispatch order = run order; replacements appended
    order = list(queue)                 # run order incl. replacements (for the LF rule)
    used = {'L': 0, 'N': 0}
    running = {}
    retried = set()
    if os.path.exists(LOG):                       # resume: replacements already made by an earlier driver
        for line in open(LOG):
            e = json.loads(line)
            if e.get('event') == 'replacement' and e['replacement'] not in order:
                queue.append(e['replacement']); order.append(e['replacement'])
                reserve[e['group']].remove(e['replacement']); used[e['group']] += 1
            if e.get('event') == 'retry':
                retried.add(e['jid'])
    for j in list(queue):                         # orphaned processes of an earlier driver: watch, do not relaunch
        if alive(j):
            queue.remove(j)
            th = threading.Thread(target=lambda jj=j: [time.sleep(30) for _ in iter(lambda: alive(jj), False)])
            th.start(); running[j] = th
            log(event='adopt_running', jid=j)
    log(event='start', n=len(queue), ncores=args.ncores)
    P.update('driver started')
    lf_started, lf_threads = [], []

    def lf_certain():
        """Crystals certainly in the LF set: complete crystals preceding the first undecided one in run order."""
        out = []
        for j in order:
            st = status(j)
            if st == 'complete':
                out.append(j)
            elif st == 'pending' or j in running or j in queue:
                break
            if len(out) == N_LF:
                break
        return out

    while queue or running or (not args.no_lf and (len(lf_started) < N_LF or any(t.is_alive() for t in lf_threads))):
        for jid, th in list(running.items()):
            if not th.is_alive():
                del running[jid]
                st = status(jid)
                if st == 'error' and jid not in retried:     # post hoc P-3: code errors are retried, not replaced
                    retried.add(jid)
                    os.rename(os.path.join(C.RUNDIR, jid, 'ERROR_primary.json'),
                              os.path.join(C.RUNDIR, jid, f'ERROR_primary_{int(time.time())}.json'))
                    queue.insert(0, jid)
                    log(event='retry', jid=jid)
                    continue
                if st in ('excluded', 'error'):
                    g = group[jid]
                    if used[g] < MAX_REPLACEMENTS[g] and reserve[g]:
                        r = reserve[g].pop(0)
                        used[g] += 1
                        queue.append(r); order.append(r)
                        log(event='replacement', excluded=jid, status=st, replacement=r, group=g)
                    else:
                        log(event='no_replacement', excluded=jid, group=g)
                P.update(f'{jid} finished ({st})', status='running' if (queue or running) else 'done')
        busy = len(running) + sum(t.is_alive() for t in lf_threads)
        while queue and busy < args.ncores:
            jid = queue.pop(0)
            if status(jid) in ('complete', 'excluded'):
                log(event='skip_done', jid=jid)
                continue
            th = threading.Thread(target=run, args=(jid,))
            th.start(); running[jid] = th; busy += 1
            log(event='dispatch', jid=jid)
        if not args.no_lf and not queue and busy < args.ncores:
            cert = lf_certain()
            for j in cert:
                if j not in lf_started and busy < args.ncores and not alive(j):
                    k = len(lf_started)
                    ex = ('--lf', '--lf-ecut-check') if k < N_LF_ECUT_CHECK else ('--lf',)
                    t = threading.Thread(target=run, args=(j, ex)); t.start()
                    lf_started.append(j); lf_threads.append(t); busy += 1
                    log(event='dispatch_lf', jid=j, rank=k + 1)
                    P.update_lf(f'{j} dispatched')
            if not running and not queue and len(cert) < N_LF and len(lf_started) == len(cert):
                log(event='lf_short', n=len(cert))   # fewer than 15 complete crystals exist
                if not any(t.is_alive() for t in lf_threads):
                    break
        if not args.no_lf and lf_threads:
            P.update_lf('running')
        time.sleep(5)
    json.dump({'run_order': order, 'lf_crystals': lf_started, 'lf_ecut_check': lf_started[:N_LF_ECUT_CHECK]},
              open(os.path.join(C.OUTDIR, 'run_order_actual.json'), 'w'), indent=1)
    P.update('primary pass finished', status='done')
    if not args.no_lf:
        P.update_lf('local-field benchmark finished', status='done')
    log(event='all_done')


if __name__ == '__main__':
    main()
