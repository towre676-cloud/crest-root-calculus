"""Regenerate the descents. Run next to the census and rational-lists inputs."""
from pathlib import Path
import sys,gzip,json,argparse
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parent
sys.path.append(str(root.parent))
from selmer import selmer_finish,finish,scan
from independent import check

def verify(j):
    data=json.loads(json.dumps(scan(j['key'])))
    check(data)
    assert len(data['records'])==j['count']
    finish(data)
    if j['extra_descent']:selmer_finish(data)
    for k in (["complete","finite_x","missing_twists","unresolved"] if j["complete"] else ["complete"]):
        assert data[k]==j[k],(j['key'],k,data[k],j[k])
    if not j['complete']:
        assert len(data['unresolved'])==len(j['unresolved']) and data['missing_twists']==j['missing_twists']
    print(j['key'],j['count'],j['complete'],flush=True)
    return data['complete']
def verify4(j):
    from bi_scan import test,full
    data=json.loads(json.dumps(full(j['s'],tuple(j['field']),j['c'])))
    assert data['dim']==j['dim']
    if data['paths'] is None:
        assert not j['complete'] and j['count'] is None
        return False
    assert len(data['paths'])==j['count']>0
    counts,xx,w=test(data)
    assert (not sum(counts[1:]))==j['complete']
    if j['complete']:
        assert len(w)==j['count'] and xx==j['extra']
    print(j['s'],j['field'],j['c'],j['count'],j['complete'],flush=True)
    return j['complete']
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--degree',type=int,choices=[2,4])
    args=parser.parse_args()
    for degree,fn,file in [(2,verify,'targets'),(4,verify4,'higher')]:
        if args.degree and args.degree!=degree:continue
        jobs=json.load(gzip.open(root/(file+'.json.gz')))
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            print('complete targets',sum(pool.map(fn,jobs)),'of',len(jobs))
