#!/usr/bin/env python3
"""Replay from source; do not use stored survivor or content receipts."""
from pathlib import Path
import subprocess,sys,time
ROOT=Path(__file__).resolve().parent
assert Path.cwd()==ROOT and __debug__
def run(name,*args):
    cmd=[sys.executable,'-u',name,*map(str,args)];print('\n>>>',' '.join(cmd),flush=True);subprocess.run(cmd,check=True)
if __name__=='__main__':
    st=time.monotonic()
    keys=[(3,13,1),(5,13,-13)]
    if len(sys.argv)>1:keys=[tuple(map(int,sys.argv[1:4]))]
    for k in keys:
        run('campaign.py',*k)
        run('height_driver.py',*k,'rational')
        for idx in range(3):run('full_content.py',*k,idx)
        run('screen2.py',*k,0)
        run('invariant_chart.py',*k,0)
        run('refine.py',*k,0)
        run('branch_refine.py',*k,0)
        run('quadratic_mw.py',*k,0,113)
    if len(sys.argv)==1:run('verify_completion.py')
    print('REPLAY PASSED',keys,'seconds',round(time.monotonic()-st,3),flush=True)
