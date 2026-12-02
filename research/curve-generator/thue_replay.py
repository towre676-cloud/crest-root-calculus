"""Replay a v1 Pell model from the expanded equations alone (SymPy and cypari2)."""
import json
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

import sympy as sp
from cypari2 import Pari


def square_roots(q):
    q = Fraction(q)
    if q < 0:
        return []
    n, d = isqrt(q.numerator), isqrt(q.denominator)
    if n*n != q.numerator or d*d != q.denominator:
        return []
    return sorted({Fraction(n,d), Fraction(-n,d)})


@lru_cache(None)
def fourths(m):
    return {pow(i, 4, m) for i in range(m)}


def local_obstruction(A, B, c):
    for m in (16, 3, 5, 7, 9, 11, 13, 17, 19, 23, 29, 31, 41, 73, 97):
        residues = fourths(m)
        values = {A*A*i % m for i in residues}
        if all((c+2*B*B*j) % m not in values for j in residues):
            return m
    return None


def replay(model):
    x = sp.symbols('x')
    if model['family'] != 'pell' or model['field'] != 'Q' or model['g'] != [0,50,-15,1]:
        raise ValueError('Expected a Pell model over Q')
    H = sp.Poly.from_list(list(reversed(model['H'])), x, domain=sp.ZZ)
    G = sp.Poly(x*x-2, x)
    G = G.set_domain(sp.ZZ)
    content, factors = (H-4*G**4).factor_list()
    croot, exact = sp.integer_nthroot(content, 4)
    if not exact or any(e%4 for p,e in factors):
        raise ValueError('Invalid fourth power')
    P = sp.Poly(int(croot),x)
    for p,e in factors:
        P *= p**(e//4)
    b, s, j = map(int,P.all_coeffs())
    a, d = j+2*b, model['d']
    if not (1 <= b <= 6 and abs(a)<=20 and abs(s)<=9 and s%2 and d in (-30,-15,-10,-7,-6,-5,-3,-2,-1,1,2,3,5,6,7,10,15,30)):
        raise ValueError('Outside the v1 parameter ranges')
    assert P**4+4*G**4 == H and H.is_sqf and not square_roots(H.LC())
    R = abs(a*a-2*s*s)
    assert R
    levels = sorted({sign*i for i in sp.divisors(R) for sign in (-1,1)})
    def classes(n):
        return sp.divisors(sp.prod(sp.factorint(n)))
    candidates = {Fraction(t) for t in (0,5,10)}
    pari=Pari()
    pari.allocatemem(32_000_000, 512_000_000, silent=True)
    exclusions, jobs = [], []
    for A,B in product(classes(10*abs(d)), classes(abs(d))):
        if gcd(A,B)>1:
            continue
        tnf=None
        for c in levels:
            mod=local_obstruction(A,B,c)
            if mod is not None:
                exclusions.append([A,B,c,mod])
                continue
            if tnf is None:
                tnf=pari.thueinit(pari('x')**4-2*(A*B)**2,1)
            raw=pari.thue(tnf,c*A*A)
            jobs.append([A,B,c,len(raw)])
            for u,v in raw:
                U,V=abs(int(u)),abs(int(v))
                assert U**4-2*(A*B)**2*V**4==c*A*A
                if not U or not V or U%A:
                    continue
                N,D=A*(U//A)**2,B*V*V
                if gcd(N,D)==1:
                    candidates.update([Fraction(N,D),Fraction(-N,D)])
    points=[]
    for t in sorted(candidates):
        h=Fraction(H.eval(sp.Rational(t.numerator,t.denominator)))
        roots_z=square_roots(t*(t-5)*(t-10)/d)
        points += [[str(t),str(y),str(z)] for y,z in product(square_roots(h),roots_z)]
    return dict(field='Q',pari=str(pari('version()')),thueinit_flag=1,norm_multiple=R,
                norm_levels=levels,modular_exclusions=exclusions,thue_jobs=jobs,
                candidates_checked=len(candidates),points=points,infinity=0)


if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps(replay(data.get('model', data)),indent=2))
