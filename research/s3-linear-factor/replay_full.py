"""Independently rerun every source generator or selected q and compare byte exact logs."""
from pathlib import Path
import argparse,concurrent.futures,subprocess
from prepare_next_shapes import prepare
HERE=Path(__file__).resolve().parent
SHAPES=(8,11,12,13,17,18,21,27)
BLOCKS={8:((0,14),(14,28),(28,42),(42,54)),
       18:((0,11),(11,22),(22,33),(33,43))}

def task(q,k,lo,hi):
    rec=prepare(q)
    pair=rec['pairs'][k]
    casefile=HERE/rec['casefile']
    cmd=[str(HERE/'sieve'),str(rec['B']),str(casefile),str(rec['m']),
         *map(str,rec['roots']),str(lo),str(hi),str(pair)]
    data=subprocess.run(cmd,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE).stdout
    if q in BLOCKS:name=f'squareclass_q{q}_p{pair}_{lo}_{hi}.log'
    elif q==21:name='squareclass_q21_pair0.log' if pair==0 else 'squareclass_q21_altpair.log'
    else:name=f'squareclass_q{q}_pair{pair}.log'
    actual=(HERE/name).read_bytes()
    if actual!=data:
        raise AssertionError(f'New output differs from frozen {name}; expected {len(actual)} bytes, got {len(data)}')
    print('PASS byte-replayed',name, 'B',rec['B'],'rows',hi-lo,flush=True)
    return name

def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--q',nargs='*',type=int,default=list(SHAPES))
    pa.add_argument('--jobs',type=int,default=4)
    a=pa.parse_args()
    assert 1<=a.jobs<=8
    tasks=[]
    for q in a.q:
        if q not in SHAPES:raise ValueError(q)
        rec=prepare(q)
        for i in (0,1):
            for lo,hi in BLOCKS.get(q,((0,rec['selmer_three']),)):
                tasks.append((q,i,lo,hi))
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as executor:
        futures=[executor.submit(task,*t) for t in tasks]
        for f in concurrent.futures.as_completed(futures):f.result()
    print('PASS all',len(tasks),'requested exhaustive C++ source reproductions')

if __name__=='__main__':main()
