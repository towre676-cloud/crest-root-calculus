#!/usr/bin/env python3
"""Exact optimization of the rank-one height ceiling over two Fricke charts.

Proves duplication Bezout certificates for 97 integer q and their rational
Fricke partners q*=3(q+1)/(q-3), rather than trusting a numeric fit.
Uses the inherited height_oracle's primitive quartic construction.
"""
from pathlib import Path
from fractions import Fraction as F
import csv,json,math,sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'s3-infinite-prime'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'s3-density-height'))
from height_oracle import coeffs,matrix,floor_nth_root


def certify_rational(q):
    q=F(q)
    F0,G0=coeffs(s.Rational(q.numerator,q.denominator))
    M=matrix(F0,G0)
    det=int(M.det(method='domain-ge'))
    assert det
    # Domain-matrix inverse is fraction-free; det * inverse is the adjugate.
    adj=M.inv(method='DM')*det
    assert M*adj==s.eye(8)*det
    sign=1 if det>0 else -1
    a=[int(sign*v) for v in adj[:,7]]
    b=[int(sign*v) for v in adj[:,0]]
    gcd=math.gcd(abs(det),*[abs(x) for x in a+b])
    a=[x//gcd for x in a]; b=[x//gcd for x in b]
    mult=abs(det)//gcd
    for coef,which in [(a,7),(b,0)]:
        out=[sum(F0[k-i]*coef[i]+G0[k-i]*coef[4+i]
                 for i in range(4) if 0<=k-i<=4)
             for k in range(8)]
        assert out==[mult if k==which else 0 for k in range(8)]
    cplus=max(sum(map(abs,F0)),sum(map(abs,G0)))
    cminus=max(sum(map(abs,a)),sum(map(abs,b)))
    C=max(cplus,cminus)
    H=floor_nth_root(16**15*C**5,18)
    assert H**18<=16**15*C**5<(H+1)**18
    return dict(q=str(q),quartic_F=F0,quartic_G=G0,
                common_multiplier=str(mult),bezout_for_a7=a,
                bezout_for_b7=b,Cplus=str(cplus),Cminus=str(cminus),
                C4=str(C),H_w=str(H))


def generate():
    rows=[]
    for n in range(4,101):
        q=F(n); star=F(3*(n+1),n-3)
        c=certify_rational(q);d=certify_rational(star)
        h,h2=int(c['H_w']),int(d['H_w'])
        rows.append(dict(q=n,fricke_q=str(star),H_original=h,H_fricke=h2,
                         H_optimal=min(h,h2),selected='fricke' if h2<h else 'original',
                         improvement_ratio_numerator=h,improvement_ratio_denominator=min(h,h2),
                         original_cert=c,fricke_cert=d))
        print(n,h,h2,flush=True)
    result=dict(theorem='For each rank<=1 S3 curve C(q,A), rational Fricke-isomorphic C(q*, -A) permits finite search with min of two rigorously derived H(w) ceilings.',
                count=len(rows),improved_by_fricke=sum(r['selected']=='fricke' for r in rows),rows=rows)
    here=Path(__file__).parent
    (here/'fricke_height_4_100.json').write_text(json.dumps(result,indent=1)+'\n')
    with open(here/'fricke_height_4_100.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['q','qstar','H_original','H_fricke','H_optimal','selected'])
        w.writerows((r['q'],r['fricke_q'],r['H_original'],r['H_fricke'],r['H_optimal'],r['selected']) for r in rows)
    return result

if __name__=='__main__':generate()