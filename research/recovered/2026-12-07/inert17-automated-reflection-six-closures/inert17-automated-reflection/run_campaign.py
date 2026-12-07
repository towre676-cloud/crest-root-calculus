#!/usr/bin/env python3
"""One-command replay of the six certified rank-two cases.
Rebuilds every cover, reflection system, rank-one model, local partition,
height isolation, terminal-prime receipt and the six new source point lists.
"""
import json,sys,subprocess,time
from pathlib import Path
from collections import Counter
from fractions import Fraction
ROOT=Path(__file__).resolve().parent
assert __debug__, 'Assertions must be enabled'
assert Path.cwd()==ROOT, 'Run from the unpacked campaign directory'

def run(script,*args):
    cmd=[sys.executable,'-u',script,*map(str,args)];print('\n>>>',' '.join(cmd),flush=True)
    subprocess.run(cmd,check=True)

def main():
    start=time.monotonic()
    bases=json.load(open('basis_results.json'))['norm_height_bases']
    keys=[tuple(b['key']) for b in bases if b['invertible'] and b['smooth']]
    for k in keys:run('campaign.py',*k)
    run('systems.py')
    systems=json.load(open('systems.json'))
    # A transported system is evaluated after its source. The final verifier
    # independently checks completeness of the source before accepting transfer.
    for k in keys:
        rows=[r for r in systems if tuple(r['key'])==k and r['status']=='locally_possible']
        transport=bool(rows) and all(r.get('equivalences') for r in rows)
        mode='both' if rows and not transport else 'rational'
        # Avoid accidentally using stale height receipts from another run.
        for m in ('both','rational','reflection'):
            fn=Path('height_'+'_'.join(map(str,k))+'_'+m+'.json')
            if fn.exists():fn.unlink()
        run('height_driver.py',*k,mode)
    run('mw_driver.py')
    run('complete_points.py')
    run('report_campaign.py')
    print('ALL ASSERTIONS PASSED; elapsed seconds',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':main()
