#!/usr/bin/env python3
"""Prove the missing rational twist for (14,13,3) by a four-form quotient.

Run from any directory below the repository's research tree. Needs Python 3.10+
and a C++17 compiler. All computations, including L-value enclosures, are exact.
"""
import gzip
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in (HERE, *HERE.parents) if (p/'recovered/2026-12-07').is_dir())
ARCHIVE = RESEARCH/'recovered/2026-12-07/inert17-invariant-prime113-two-closures'
sys.path.insert(0, str(ARCHIVE))
from height_driver import RationalCover
from campaign import Campaign
from rank_screen import bounds, prime_factors, sf
from basis_witnesses import card

SCALE = 10**35
LENGTH = 500000
ROOTS = (0, 74115, 3404715)


def atan_series(x, k):
    return sum((-1)**i * x**(2*i+1)/(2*i+1) for i in range(k))


def pi_bounds():
    # Machin's identity pi/4 = 4 atan(1/5) - atan(1/239).
    a, b = Q(1, 5), Q(1, 239)
    return (16*atan_series(a, 30)-4*atan_series(b, 31),
            16*atan_series(a, 31)-4*atan_series(b, 30))


def exp_neg(x, terms):
    term = total = Q(1)
    for j in range(1, terms):
        term *= -x/j
        total += term
    return total


def nome_bounds(N):
    p, q = pi_bounds()
    root = isqrt(N*SCALE**2)
    h0 = 2*p*SCALE/(root+1)
    h1 = 2*q*SCALE/root
    assert 0 < h0 < h1 < 1
    lower = SCALE*exp_neg(h1, 10)
    upper = SCALE*exp_neg(h0, 11)
    return lower.__floor__(), upper.__ceil__()


def interval_sums(coefficients, N):
    """Enclose f(i/sqrt(N)) and twice the central exponential sum."""
    lo, hi = nome_bounds(N)
    wlo = whi = SCALE
    flo = fhi = central_lo = central_hi = 0
    for n, a in enumerate(coefficients, 1):
        wlo = (wlo*lo)//SCALE
        whi = -((-whi*hi)//SCALE)
        v, w = (a*wlo,a*whi) if a >= 0 else (a*whi,a*wlo)
        flo += v
        fhi += w
        central_lo += (2*v)//n
        central_hi += -((-2*w)//n)
    m = len(coefficients)
    q = Q(hi, SCALE)
    power = Q(whi, SCALE)*q
    # |a_n| <= tau(n)*sqrt(n) <= 2n for all n.
    tail_f = 2*power*((m+1)/(1-q)+q/(1-q)**2)
    tail_l = 4*power/(1-q)
    return (Q(flo,SCALE)-tail_f, Q(fhi,SCALE)+tail_f,
            Q(central_lo,SCALE)-tail_l, Q(central_hi,SCALE)+tail_l)


def cover():
    s = 14
    forms = [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,1-s)]
    bad = sorted({2, *prime_factors(39), *(p for i,(a,b) in enumerate(forms)
                  for u,t in forms[:i] for p in prime_factors(a*t-b*u))})
    R = RationalCover(SimpleNamespace(forms=forms,bad=bad))
    rows, _ = R.cover(39)
    paths = {tuple(row['path']) for row in rows}
    assert len(paths) == 6
    # For a nonbranch point the six ratios ell_i/ell_5 have these masks.
    # Under v -> 1-v the forms all acquire a minus sign; under rotation
    # (A,B)->(B,B-A) the coefficient signs are (+,-,+,+,-,+).
    # Normalize each transformed tuple by its last form.
    perms = []
    for matrix in [(1,-1,0,-1),(0,1,-1,1)]:
        a,b,c,d = matrix
        transformed = [(i*a+j*c,i*b+j*d) for i,j in forms]
        indices, signs = [], []
        for u,v in transformed:
            hits = [(i, int(e<0)) for i,(z,t) in enumerate(forms)
                    for e in (-1,1) if (u,v)==(e*z,e*t)]
            (i, sign), = hits
            indices.append(i)
            signs.append(sign)
        perms.append((indices, signs))
    path = (0,83,64,104,95,0)
    orbit = {path}
    while True:
        nxt = set(orbit)
        for row in orbit:
            for ix, signs in perms:
                b = tuple(row[i]^sign for i,sign in zip(ix,signs))
                nxt.add(tuple(a^b[-1] for a in b))
        if nxt == orbit: break
        orbit = nxt
    assert orbit == paths
    indices = (0,1,2,4)
    mask = 0
    for i in indices:
        mask ^= path[i]
    h = R.EL[mask]
    assert h == 915
    a,b = forms[indices[-1]]
    pairs = [(u,a*t-b*u) for u,t in [forms[i] for i in indices[:-1]]]
    L = a*h
    for _,t in pairs: L *= t
    roots = sorted(-L*u//t for u,t in pairs)
    assert all(L*u % t == 0 for u,t in pairs)
    g = gcd(roots[1]-roots[0], roots[2]-roots[0])
    divisor = g//sf(g)
    assert isqrt(divisor)**2 == divisor
    assert tuple((t-roots[0])//divisor for t in roots) == ROOTS
    assert all((t-roots[0]) % divisor == 0 for t in roots)
    # Good odd rational places inject rational torsion.
    orders = [(p,card(ROOTS,p)) for p in [11,17,19,23,29,31]]
    assert gcd(*(n for _,n in orders)) == 4
    return h, L, roots, divisor, orders


def main():
    if not __debug__: raise RuntimeError('Use Python without -O.')
    h,L,roots,divisor,orders = cover()
    print('six paths, one orbit; four-form quotient',h,L,roots,divisor,orders,flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'compute')
        subprocess.run(['c++','-O3','-std=c++17', str(HERE/'rational14_coefficients.cpp'),
                        '-o',exe],check=True)
        coefficients = list(map(int,subprocess.check_output([exe]).split()))
    assert len(coefficients) == LENGTH and coefficients[0] == 1
    # Independent direct point-count checks, including singular reductions at odd bad p.
    for p in range(3,999,2):
        if prime_factors(p)==[p]:
            assert coefficients[p-1] == p+1-card(ROOTS,p)
    for k in range(9):
        N = 76187475*2**k
        fl,fu,ll,lu = interval_sums(coefficients,N)
        assert fl > 0 and ll > 2 and lu < 5
        print('candidate v2(N)',k,'f interval x 100',int(100*fl),-((-100*fu).__floor__()),
              'central interval x 100',int(100*ll),-((-100*lu).__floor__()))
    field_cover = Campaign(14,13,3).run()
    assert len(field_cover['rows']) == 12
    assert all(r['status'] == 'trace_empty' and any(not option['good'] for option in r['options'])
               for r in field_cover['rows'])
    with gzip.open(RESEARCH/'field-descent/quadratic/targets.json.gz') as file:
        row, = [r for r in json.load(file) if r['key']==[14,13,3]]
    assert row['missing_twists']==[39] and row['unresolved']==[]
    xx = set(map(Q,row['finite_x']))
    expected = {Q(-1,27), Q(-13,168), Q(-13,183), Q(-14,183), Q(-14,195)}
    assert xx == expected
    with gzip.open(RESEARCH/'field-descent/census.json.gz') as file:
        census = json.load(file)
    row, = [r for r in census if r.get('quadratic_target')==[14,13,3] and r['status']=='open']
    rational, = [r for r in census if r['seed']==2 and r['field']==[0,1]]
    assert rational['status']=='complete' and rational['f']==row['f'] and rational['total']==6
    assert {(Q(x),Q(y)) for x,y in rational['affine_points']} == {(x,Q(0)) for x in expected}
    assert row['seed']==2 and row['field']==[-13,0,1]
    for x in expected:
        assert sum(a*x**i for i,a in enumerate(row['f'])) == 0
    print('seed 2, Q(sqrt(13)): infinity and',sorted(expected),'all affine y=0')


if __name__ == '__main__':
    main()
