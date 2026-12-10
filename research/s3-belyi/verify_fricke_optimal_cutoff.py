#!/usr/bin/env python3
"""Independent standard-library verification of Fricke-optimized squarefree twist cutoffs.

Verifies the exact integer-root normalization and divisibility bound, not a
claim that every large twist has rank at most one.
"""
from fractions import Fraction
from math import gcd
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent

def integral_roots(q):
    ratios=(q,(q+3)/(q-1),(q-3)/(q+1))
    m=1
    for v in ratios:m=m*v.denominator//gcd(m,v.denominator)
    assert all((v*m).denominator==1 for v in ratios)
    R=[int(v*m) for v in ratios]
    assert all(R) and len(set(r*r for r in R))==3
    assert gcd(m,*R)==1
    return m,R

def bound(q,b):
    m,R=integral_roots(q)
    prod=1
    for r in R: prod*=max(r*r,abs(m*m-r*r))
    return (m,R,prod,int(b)**6*prod)

def verify(path):
    x=json.loads(Path(path).read_text());assert x['count']==97
    good=[]
    for i,row in enumerate(x['rows']):
        q=4+i
        assert row['q']==q
        star=Fraction(3*(q+1),q-3)
        assert Fraction(row['fricke_q'])==star
        for key,qq in [('original',Fraction(q)),('fricke',star)]:
            cert=row[key]
            m,R,p,T=bound(qq,cert['H_w'])
            assert (Fraction(cert['q']),cert['m'],cert['roots'])==(qq,m,R)
            assert int(cert['factor_bound'])==p
            assert int(cert['cutoff'])==T
        orig=int(row['original']['cutoff']); fr=int(row['fricke']['cutoff'])
        assert row['selected']==('fricke' if fr<orig else 'original')
        assert int(row['optimal_cutoff'])==min(orig,fr)
        good.append(fr<orig)
    assert len(good)==97 and sum(good)==32
    print('PASS 97 exact Fricke-optimized twist cutoffs; 32 improved; no floating arithmetic')
    for q in (6,12,24,48,96):
        row=x['rows'][q-4]
        print('q',q,'reduced cutoff by exact factor', Fraction(row['original']['cutoff'],row['fricke']['cutoff']))

if __name__=='__main__': verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'fricke_optimal_twist_cutoffs.json')