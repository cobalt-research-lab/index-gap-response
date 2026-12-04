"""A-40 runner: compute single named A-36 primary states for one crystal on a remote host (GitHub Codespaces).

Uses the A-36 code unchanged (run_crystal.py with post hoc fixes P-1..P-3, common.py); only the dispatch differs:
one state per process so that the missing states of a crystal can run in parallel. Every file it writes is tagged
host = 'codespace' (and the codespace name), so it can be told apart from the Mac results.

Usage:
  python run_states_a40.py JID STATE [STATE ...] --outdir RUNS --host NAME
      STATE: tb09_h-3.0 ... tb09_h+3.0 (TB09, c fixed at c0 from tb09_ladder.json, chosen mesh/nbands)
             pbe_ladder (PBE SCF at 0 % and k-ladder starting at the TB09 chosen density -> pbe_h+0.0)
             tb09_ladder (validation gate only: recompute the TB09 0 % ladder in a separate outdir)
"""
import argparse
import json
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import run_crystal as R  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('jid')
    ap.add_argument('states', nargs='+')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--host', required=True)
    args = ap.parse_args()

    _save = R.Crystal.save

    def save(self, state, res, spec=None):
        res.update({'host': 'codespace', 'host_name': args.host, 'amendment': 'A-40'})
        return _save(self, state, res, spec)

    R.Crystal.save = save
    pool = C.load_pool()
    cr = R.Crystal(args.jid, args.outdir, pool)
    for st in args.states:
        try:
            if st == 'tb09_ladder':
                cr.ladder('TB09')
                continue
            lad = cr.done('tb09_ladder')
            if not lad or lad.get('status') != 'ok':
                raise SystemExit(f'{args.jid}: no TB09 ladder in {cr.dir}')
            ch = lad['ladder'][lad['chosen']]
            if st == 'pbe_ladder':
                cr.ladder('PBE', start_density=ch['density'])
            elif st.startswith('tb09_h'):
                p = float(st[len('tb09_h'):])
                assert p in C.HYDRO and p != 0.0, st
                cr.state('TB09', 'h', p, lad['scf']['tb09_c'], ch['mesh'], lad['nbands'], 'fixed')
            else:
                raise ValueError(f'unsupported state {st}')
        except Exception:
            C.write_json_atomic(os.path.join(cr.dir, f'ERROR_a40_{st}.json'),
                                {'jid': args.jid, 'state': st, 'host': 'codespace', 'host_name': args.host,
                                 'utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                                 'traceback': traceback.format_exc()})
            print(traceback.format_exc(), flush=True)


if __name__ == '__main__':
    main()
