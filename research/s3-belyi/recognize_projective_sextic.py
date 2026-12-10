#!/usr/bin/env python3
"""Recover a hidden rational S3 split-genus-two sextic after a Möbius change.

Input model y^2=A*prod_{i=1}^6 (x-e_i) with SIX DISTINCT FINITE
rational branch points. Enumerates 15 pairings to find rational
involutions and their two rational fixed points. Conjugates the
involution to w->-w, then runs the cubic branch-root recognizer.

All transformations, twist coefficients, and isogeny data are exact Q.
Use sympy for a 3x4 rational nullspace; no numerical root finding.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd,isqrt
from functools import reduce
import json,argparse
import sympy as s
from recognize_s3 import canonical_q_from_positive_roots,modular_t,invariant_j_pair
from s3_isogeny_certificate import checked_curve_certificate,asnum


def pairings(indices):
    indices=tuple(indices)
    if not indices:
        yield ();return
    i=indices[0]
    for k in range(1,len(indices)):
        j=indices[k]
        rest=indices[1:k]+indices[k+1:]
        for p in pairings(rest):yield ((i,j),)+p


def frac_sqrt(x):
    x=F(x)
    if x<0:return None
    aa,bb=isqrt(x.numerator),isqrt(x.denominator)
    return F(aa,bb) if aa*aa==x.numerator and bb*bb==x.denominator else None


def normalized_matrix(vals):
    vals=[F(x) for x in vals]
    l=1
    for x in vals:l=l*x.denominator//gcd(l,x.denominator)
    ints=[int(x*l) for x in vals]
    gg=reduce(gcd,ints)
    ints=[x//abs(gg) for x in ints]
    if next(x for x in ints if x)!=abs(next(x for x in ints if x)):
        ints=[-x for x in ints]
    return tuple(map(F,ints))


def Mapply(M,x):
    a,b,c,d=M; x=F(x)
    den=c*x+d
    if den==0:raise ZeroDivisionError('M sends a branch to infinity')
    return (a*x+b)/den


def candidate_mobius(xs,ys):
    M=s.Matrix([[s.Rational(x.numerator,x.denominator),s.Integer(1),
                 -s.Rational((x*y).numerator,(x*y).denominator),
                 -s.Rational(y.numerator,y.denominator)] for x,y in zip(xs,ys)])
    basis=M.nullspace()
    if len(basis)!=1:return None
    entries=normalized_matrix([F(int(x.p),int(x.q)) for x in basis[0]])
    a,b,c,d=entries
    if a*d-b*c==0:return None
    return entries


def fixed_points_of_involution(M):
    a,b,c,d=M
    if c==0:
        if d==a:return []
        return [F(b,d-a),None]
    disc=(d-a)**2+4*b*c
    sq=frac_sqrt(disc)
    if sq is None or sq==0:return []
    return [F(a-d+sq,2*c),F(a-d-sq,2*c)]


def chart_from_fixed(f0,f1):
    # w=(x-f0)/(x-f1), with proper branches if either pole is infinity.
    if f0 is None and f1 is None:raise ValueError('Identical fixed points')
    if f0 is None:return (F(0),F(1),F(1),-F(f1))
    if f1 is None:return (F(1),-F(f0),F(0),F(1))
    return (F(1),-F(f0),F(1),-F(f1))


def detect(e,A=1):
    e=list(map(F,e));A=F(A)
    if A==0 or len(e)!=6 or len(set(e))!=6:
        raise ValueError('Need six distinct finite rational branch roots and nonzero A')
    results=[];involutions=[]
    for P in pairings(range(6)):
        # Candidate involution from 3 independent exchanges.
        M=candidate_mobius([e[i] for i,j in P],[e[j] for i,j in P])
        if M is None:continue
        try:
            if any(Mapply(M,e[i])!=e[j] or Mapply(M,e[j])!=e[i] for i,j in P):
                continue
        except ZeroDivisionError:continue
        fixed=fixed_points_of_involution(M)
        if len(fixed)!=2:continue
        involutions.append(dict(pairing=P, involution_matrix=tuple(map(asnum,M)),
                                fixed=['infinity' if z is None else asnum(z) for z in fixed]))
        for f0,f1 in (fixed, fixed[::-1]):
            Z=normalized_matrix(chart_from_fixed(f0,f1))
            try:tw=[Mapply(Z,x) for x in e]
            except ZeroDivisionError:continue
            tset=set(tw)
            if tset!={-x for x in tset}:continue
            rr=sorted({abs(x) for x in tw},reverse=True)
            if len(rr)!=3 or 0 in rr:continue
            q_m=canonical_q_from_positive_roots(rr)
            if q_m is None:continue
            # Transform y via (a-cw)^3, where w=(ax+b)/(cx+d).
            aa,bb,cc,dd=Z
            newA=A
            for x in e:newA*=cc*x+dd
            cert=checked_curve_certificate(rr,newA)
            results.append(dict(pairing=P,
                       involution_matrix=list(map(asnum,M)),
                       even_coordinate_matrix=list(map(asnum,Z)),
                       rational_fixed_points=['infinity' if z is None else asnum(z) for z in fixed],
                       even_roots=list(map(asnum,rr)),
                       even_twist_A=asnum(newA),
                       normalized_q=asnum(q_m[0]),normalized_m=asnum(q_m[1]),
                       modular_t=asnum(modular_t(q_m[0])),
                       exact_3_isogeny=cert))
    # No orientation-dependent guess: every returned transformation is checked.
    return {'original_roots':[asnum(x) for x in e],
            'original_A':asnum(A),
            'rational_pairing_involutions':involutions,
            'S3_even_charts':results,
            'recognized':len(results)>0}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('A');p.add_argument('roots',nargs=6)
    a=p.parse_args()
    print(json.dumps(detect(a.roots,a.A),indent=2))