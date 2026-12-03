"""Audit the two p-adic images from saved R residues independently of the supplied comparator."""
import argparse
from hashlib import sha256
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

POLYS=((-15435,-31773,24168,23040),(-22607130,810446,-8398,26))
MAPS=((1575,960),(0,15))
P=17
def vp(n):
    if n==0:return float('inf')
    v=0
    while n%P==0:n//=P;v+=1
    return v
def residue(record):
    if record.get('zero'):return 0,0,30
    a=record['residue_mod_p_absprec'];s=record['scale_shift'];N=record['absprec']
    assert s==max(0,-record['val']) and vp(a)-s==record['val'] and N>record['val']
    return a,s,N
def analyse(path,index):
    raw=path.read_bytes()
    digest=sha256(raw).hexdigest()
    src=json.loads(raw)
    del raw
    off,k=MAPS[index]
    co=POLYS[index]
    assert src['seed']==8 and src['p']==P and src['n']==30
    assert src['key']==('8/6/1','8/6/c')[index]
    values=[];vals=Counter();ns=Counter()
    for point in src['unknown']:
        a,s,n=residue(point['R']);c,b,m=residue(point['t'])
        N=min(m,n+min(vp(a)-s,n)+vp(k))
        assert N>=17
        # Common denominator 17^(2s+b) gives an integer congruence.
        tnum=off*P**(2*s)+k*a*a
        assert (tnum*P**b-c*P**(2*s))%P**(int(N)+2*s+b)==0
        val=vp(tnum)-2*s;vals[val]+=1;ns[m]+=1
        if val>=0:values.append((tnum//P**(2*s))%P**17)
    exact=set()
    for pt in src['recognised']:
        r=F(pt['R']);z=F(pt['Z']);t=off+k*r*r
        assert sum(c*r**(2*i) for i,c in enumerate(co))==z*z and t==F(pt['t'])
        exact.add(str(t))
    return set(values),dict(sha256=digest,unknown=len(src['unknown']),recognized=len(src['recognised']),omega=src['omega_size'],valuation_counts=vals,absolute_precision_counts=ns,exact=sorted(exact))
def main():
    parser=argparse.ArgumentParser();parser.add_argument('data',type=Path);args=parser.parse_args()
    a,c=analyse(args.data/'qc-8-6-1-p17-n30.json',0);b,d=analyse(args.data/'qc-8-6-c-p17-n30.json',1)
    assert all(v>=0 for v in c['valuation_counts']) and c['unknown']==232394 and d['unknown']==104673
    for power in range(1,18):
        m=P**power
        if {v%m for v in a}.isdisjoint({v%m for v in b}):break
    else:raise ArithmeticError('Projected unknown sets overlap.')
    print(json.dumps(dict(A=c,B=d,first_disjoint_power=power,integral_distinct_residues_at_separation=[len({v%m for v in s}) for s in (a,b)]),indent=2))
if __name__=='__main__':main()
