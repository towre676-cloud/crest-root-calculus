#!/usr/bin/env python3
"""Deterministic proof-check of all 196 signed squarefree twists and 60 lists.

Does not search for new local p-adic points. Checks the recorded witnesses,
local group dimensions, exact row constraints, rational 2-torsion, good-prime
orders, and exceptional rational 3-torsion. Uses only the standard library.
"""
from fractions import Fraction
from math import gcd,isqrt,prod
from pathlib import Path
import json
from certify_residual_completion import local_class,image_2_kummer,annihilator,basis,primes_of,signed_squarefree_mask


def point_count(es,p):
    def ls(v):
        v%=p
        return 0 if not v else (1 if pow(v,(p-1)//2,p)==1 else -1)
    return p+1+sum(ls(prod(x-e for e in es)) for x in range(p))


def verify(row):
    es=row['elliptic_roots'];A=row['A'];n=len(row['signed_generators'])
    assert es==[A*r*r for r in ((273,28,15) if row['q']==13 else (1518,78,55))]
    pset={2}
    for i in range(3):
        for j in range(i):pset.update(primes_of(es[i]-es[j]))
    assert sorted(pset)==row['S'] and [-1]+row['S']==row['signed_generators']
    eq=[]
    for item in row['local_images']:
        p=item['p'];k=3 if p==2 else 2
        witnessed=[0]
        for witness in item['witnesses']:
            if witness['kind']=='infinity':v=0
            else:
                x=Fraction(witness['x'])
                if witness['kind']!='2torsion':
                    assert local_class(prod(x-e for e in es),p)==0
                v=image_2_kummer(x,es,p)
            assert v==witness['vector']
            witnessed.append(v)
        assert len(basis(witnessed))==k
        if p!=2:
            assert len(set(image_2_kummer(e,es,p) for e in es)|{0})<=4
        forms=annihilator(witnessed,2*k)
        rows=[]
        for phi in forms.values():
            r=0
            for j,g in enumerate(row['signed_generators']):
                c=local_class(g,p)
                r|=((phi&c).bit_count()%2)<<j
                r|=((phi&(c<<k)).bit_count()%2)<<(n+j)
            rows.append(r)
        assert sorted(rows)==sorted(item['equations'])
        eq.extend(rows)
    lo,mi,hi=sorted(es);x=Fraction(lo+mi,2)
    rv=int(x<es[0])+2*int(x<es[1])
    er=[(int(bool(phi&1))|(int(bool(phi&2))<<n))
        for phi in annihilator([0,rv],2).values()]
    assert sorted(er)==sorted(row['real_eqs'])
    eq+=er
    assert sorted(eq)==sorted(row['global_eqs'])
    assert 2*n-len(basis(eq))==row['selmer_dimension']
    torsion=[]
    for i,e in enumerate(es):
        a=[e-w for w in es]
        a[i]=(e-es[(i+1)%3])*(e-es[(i+2)%3])
        m=signed_squarefree_mask(a[0],row['signed_generators']) | (
            signed_squarefree_mask(a[1],row['signed_generators'])<<n)
        assert all((m&r).bit_count()%2==0 for r in eq)
        torsion.append(m)
    assert torsion==row['torsion_class_masks'] and len(basis(torsion))==2
    if row['selmer_dimension']==2:
        accum=0
        for p,o in row['good_prime_order_witnesses']:
            assert p>2 and all(p%j for j in range(3,isqrt(p)+1,2))
            assert all((es[i]-es[j])%p for i in range(3) for j in range(i))
            assert point_count(es,p)==o
            accum=gcd(accum,o)
        assert accum==row['elliptic_torsion_order_gcd'] in (4,12)
        assert row['C_rational_points_6_only']
        if accum==12:
            assert (row['q'],A)==(13,-43)
    else:
        assert not row['C_rational_points_6_only']


def main():
    d=json.loads(Path(__file__).with_name('rankzero_census.json').read_text())
    for item in d['results']:verify(item)
    assert len(d['results'])==196 and len(d['completed'])==60
    assert sorted((r['q'],r['A']) for r in d['results'] if r['C_rational_points_6_only'])==sorted((r['q'],r['A']) for r in d['completed'])
    print('PASS: 196 twist local-image/rank certificates, 60 complete six-point lists, one order-12 torsion exception')

if __name__=='__main__':main()