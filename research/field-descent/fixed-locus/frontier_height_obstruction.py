#!/usr/bin/env python3
"""Exact polarized height determinants for the rank-two real character directions."""
from fractions import Fraction
from itertools import combinations
from math import prod

from cypari2 import Pari

EXAMPLES = [
    (3,-13,-13,('-2262','49686'),('741','49686'),{19:(48,[7,1,16],2),31:(120,[26,20,5],27)}),
    (5,1,13,('-16000/121','476280000/1331'),('-12736/25','33530112/125'),
     {19:(48,[2,3,0],18),31:(120,[16,29,13],26)}),
]


def roots(s,t):
    return [t*(s*(s-1))**3,t*s**3,-t*(s-1)**3]


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    pari = Pari()
    pari.allocatemem(256000000,silent=True)
    for s,c,t,G,H,checks in EXAMPLES:
        rr = roots(s,t)
        E = pari.ellinit([0,-sum(rr),0,sum(a*b for a,b in combinations(rr,2)),-prod(rr)])
        G,H = ([pari(x) for x in R] for R in (G,H))
        assert all(pari.ellisoncurve(E,R) for R in (G,H))
        orig = roots(s,c)
        a2,a4 = -sum(orig),sum(x*y for x,y in combinations(orig,2))
        bad = list(map(int,pari.factorint(2*prod(x-y for x,y in combinations(orig,2)))[0]))
        bad = [q for q in bad if q > 1]
        for p,(multiple,expected,determinant) in checks.items():
            assert p not in bad
            height = []
            for R in (G,H,pari.elladd(E,G,H)):
                P = pari.ellmul(E,R,multiple)
                assert len(P) == 2
                X = pari(Fraction(c,t))*P[0]
                F = prod(X-e for e in orig)
                assert all(X.valuation(q) < 0 or (3*X**2+2*a2*X+a4).valuation(q) == 0
                           or (4*F).valuation(q) == 0 for q in bad)
                assert X.valuation(p) <= -2
                n = abs(int(X.numerator()))
                assert n % p
                fermat = (pow(n,p-1,p*p)-1)//p
                height.append(2*fermat*pow(p-1,-1,p)%p)
            first,second,total = height
            det = (4*first*second-(total-first-second)**2)%p
            assert height == expected and det == determinant and det
            print(s,c,t,p,multiple,height,det)


if __name__ == '__main__':
    main()
