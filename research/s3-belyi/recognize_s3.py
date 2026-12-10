#!/usr/bin/env python3
"""Exact S3 branch-root recognizer and modular Fricke interface.

For y²=A∏(z²-r_i²) with three distinct nonzero rational branch roots,
try all 48 signed orderings. A successful equality returns exact q,m
witnesses of r=(m q,m(q+3)/(q-1),m(q-3)/(q+1)).
No floating point or number-theory oracle is required.
"""
from fractions import Fraction as F
from itertools import permutations, product
import argparse, json


def cubic_identity(a,b,c):
    return a*a*b-a*a*c-a*b*b-6*a*b*c-a*c*c-b*b*c+b*c*c


def recover_ordered(a,b,c):
    """Return q,m exactly, or None if this signed ordered tuple is not S3."""
    a,b,c=map(F,(a,b,c))
    if not all((a,b,c)) or len({a*a,b*b,c*c}) != 3:
        return None
    if cubic_identity(a,b,c):
        return None
    den=2*b*c+a*(c-b)
    if den==0:
        return None
    q=-3*a*(b+c)/den
    if q in (0,1,-1,3,-3):
        return None
    m=a/q
    if (m*(q+3)/(q-1),m*(q-3)/(q+1)) != (b,c):
        return None
    return q,m


def modular_t(q):
    q=F(q)
    assert q not in (0,1,-1,3,-3)
    return (q*(q*q-9)/(q*q-1))**2


def fricke(q):
    q=F(q)
    assert q!=3
    return 3*(q+1)/(q-3)


def invariant_j_pair(q):
    t=modular_t(q)
    jp=(t+27)*(t+3)**3/t
    jm=(t+27)*(t+243)**3/t**3
    return tuple(sorted((jp,jm)))


def fraction_literal(x):
    return str(x.numerator) if x.denominator==1 else str(x)


def recognize(roots):
    roots=[F(x) for x in roots]
    if len(roots)!=3 or any(x==0 for x in roots):
        raise ValueError('Supply exactly three nonzero rational roots')
    if len({x*x for x in roots})!=3:
        raise ValueError('Branch squares must be distinct')
    found={}
    for perm in permutations(roots):
        for sgn in product((-1,1),repeat=3):
            triple=tuple(perm[i]*sgn[i] for i in range(3))
            v=recover_ordered(*triple)
            if v is None:
                continue
            q,m=v
            found[(q,m)]=triple
    return [{'q':fraction_literal(q),'m':fraction_literal(m),
             't':fraction_literal(modular_t(q)),
             'j_plus':fraction_literal(invariant_j_pair(q)[0]),
             'j_minus':fraction_literal(invariant_j_pair(q)[1]),
             'ordered_roots':[fraction_literal(v) for v in triple]}
            for (q,m),triple in sorted(found.items())]


def canonical_q_from_positive_roots(roots):
    rr=sorted((abs(F(x)) for x in roots),reverse=True)
    q_m=recover_ordered(*rr)
    if q_m is None:
        return None
    q,m=q_m
    return q_m if q>3 and m>0 else None


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots',nargs=3,help='three signed rational branch roots')
    a=parser.parse_args()
    print(json.dumps({'roots':a.roots,'witnesses':recognize(a.roots)},indent=2))