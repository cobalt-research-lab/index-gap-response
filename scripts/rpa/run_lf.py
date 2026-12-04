"""A-36 §7 local-field benchmark for one crystal: TB09 (c0, chosen mesh and bands) at -2, 0, +2 % hydrostatic,
IPA and RPA (Hartree kernel, local fields) eps at omega = 0, ecut 50 eV, eta 0.1 eV, x/y/z trace.

Checkpointed: one JSON per state in results/revision/rpa/runs/<JID>/ (finished states are skipped).
The SCF / non-SCF / response code is imported read-only from scripts/strain/run_crystal.py (same code the frozen
driver would use for its --lf mode, including post-hoc fixes P-1 and P-2), and settings from scripts/strain/common.py.
c0, the k-mesh and nbands come from the strain run's tb09_ladder.json (read-only) when it finished with status ok;
otherwise the TB09 0 % ladder is computed here with the same code and settings.

Usage: python scripts/rpa/run_lf.py JVASP-ID [--ecut-check]
"""
import argparse
import json
import os
import sys
import time
import traceback

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts', 'strain'))
import common as C  # noqa: E402
import run_crystal as RC  # noqa: E402  (read-only import; nothing in scripts/strain is modified)

OUT = os.path.join(ROOT, 'results/revision/rpa/runs')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('jid')
    ap.add_argument('--ecut-check', action='store_true')
    args = ap.parse_args()
    jid = args.jid
    cr = RC.Crystal(jid, OUT, C.load_pool())
    try:
        src = os.path.join(C.RUNDIR, jid, 'tb09_ladder.json')
        lad, lad_src = None, None
        if os.path.exists(src):
            lad, lad_src = json.load(open(src)), src
        if lad is None or lad.get('status') != 'ok':
            if lad is not None:      # strain ladder finished but failed: excluded by the frozen rule
                C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED_provisional.json'),
                                    {'jid': jid, 'reason': 'TB09 SCF failed at 0 % (strain run)', 'source': src})
                return
            lad = cr.ladder('TB09')
            lad_src = cr.path('tb09_ladder')
            if lad.get('status') != 'ok':
                C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED_provisional.json'),
                                    {'jid': jid, 'reason': 'TB09 SCF failed at 0 % (own ladder, both mixers)'})
                return
        c0 = lad['scf']['tb09_c']; mesh = lad['ladder'][lad['chosen']]['mesh']; nb = lad['nbands']
        C.write_json_atomic(os.path.join(cr.dir, 'source.json'),
                            {'jid': jid, 'ladder_source': os.path.relpath(lad_src, ROOT), 'c0': c0, 'mesh': mesh,
                             'nbands': nb, 'k_converged': lad.get('k_converged'),
                             'density': lad['ladder'][lad['chosen']]['density']})
        for p in C.LF_STATES:
            ecs = (C.LF_ECUT, C.LF_ECUT_CHECK) if (args.ecut_check and p == 0.0) else (C.LF_ECUT,)
            r = cr.state('TB09', 'h', p, c0, mesh, nb, 'fixed', lf_ecuts=ecs, prefix=f'lf_h{p:+.1f}')
            if r.get('status') != 'ok':
                C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED_provisional.json'),
                                    {'jid': jid, 'reason': f'TB09 SCF failed at {p:+.1f} % hydrostatic (LF run)'})
                return
            if r['Eg_fund'] <= C.METAL_GAP:
                C.write_json_atomic(os.path.join(cr.dir, 'EXCLUDED_provisional.json'),
                                    {'jid': jid, 'reason': f'metallization: gap {r["Eg_fund"]:.3f} eV at {p:+.1f} %'})
                return
        if args.ecut_check:
            r0 = cr.done('lf_h+0.0')
            if f'lf{int(C.LF_ECUT_CHECK)}' not in r0:     # 0 % state was run before this crystal became a top-3
                cr.state('TB09', 'h', 0.0, c0, mesh, nb, 'fixed', lf_ecuts=(C.LF_ECUT, C.LF_ECUT_CHECK),
                         prefix='lf_h+0.0_ecut100')
        C.write_json_atomic(os.path.join(cr.dir, 'DONE.json'),
                            {'jid': jid, 'utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())})
    except Exception:
        C.write_json_atomic(os.path.join(cr.dir, f'ERROR_{int(time.time())}.json'),
                            {'jid': jid, 'traceback': traceback.format_exc()})
        raise


if __name__ == '__main__':
    main()
