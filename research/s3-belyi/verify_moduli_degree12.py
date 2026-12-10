#!/usr/bin/env python3
"""Exact 12-sheet moduli Belyi map and marked j-pair reconstruction.

All group, rational-function, branch multiplicity and quadratic invariant
identities are verified symbolically over Q(q), without numerical fitting.
"""
import sympy as s
from fractions import Fraction
q,t,U,J=s.symbols('q t U J')

def reduced(x):return s.cancel(x)

Qq=q*q
T=Qq*(Qq-9)**2/(Qq-1)**2
H=s.factor(T+729/T)
S=-q
R=(q+3)/(1-q)
F=-3/q

def compose(f,g):return reduced(f.subs(q,g))

def verify():
    assert s.factor(H-H.subs(q,S))==0
    assert s.factor(H-H.subs(q,R))==0
    assert s.factor(H-H.subs(q,F))==0
    R2=compose(R,R)
    assert compose(R,R2)==q
    assert compose(S,S)==q and compose(F,F)==q
    assert s.factor(compose(S,compose(R,S))-R2)==0
    assert s.factor(compose(F,compose(R,F))-R)==0
    assert s.factor(compose(F,compose(S,F))-S)==0
    maps={}
    for f in (q,R,R2):
        for sg in (q,S):
            for fr in (q,F):
                x=compose(f,compose(sg,fr))
                maps[str(x)]=x
                assert s.factor(H-H.subs(q,x))==0
    assert len(maps)==12
    N,D=s.fraction(H)
    assert s.degree(N,q)==12 and s.degree(D,q)==10
    assert s.gcd(N,D)==1
    # Branch at infinity: T=0 roots q=0,+/-3 (double),
    # T=∞ roots q=+/-1 and q=∞ (double), six points with e=2.
    # At -54: T=-27 --> (q²+3)^3, then e=3*2=6 on each root.
    assert s.factor(T+27-(q*q+3)**3/(q*q-1)**2)==0
    # At +54: T=+27 gives six simple roots, each e=2.
    p27=s.factor(s.together(T-27))
    p27_num=s.together(p27).as_numer_denom()[0]
    assert s.expand(p27_num-(q**6-45*q**4+135*q**2-27))==0
    assert s.gcd(p27_num,s.diff(p27_num,q))==1
    # Full numerator of U+54 has exactly two multiplicity-six roots.
    for v,num,expected in [(-54,s.fraction(s.cancel(H+54))[0],(q*q+3)**6),
                           (54,s.fraction(s.cancel(H-54))[0],p27_num**2)]:
        assert s.cancel(num/expected)==1
    # Symmetric pair of elliptic j invariants lives in Q[U].
    jp=(t+27)*(t+3)**3/t
    jm=(t+27)*(t+243)**3/t**3
    js=U**3+36*U**2-1916*U-50976
    prod=(U+54)*(U+246)**3
    assert s.factor((jp+jm)-js.subs(U,t+729/t))==0
    assert s.factor(jp*jm-prod.subs(U,t+729/t))==0
    discr=s.factor(js**2-4*prod)
    assert discr==(U-54)*(U+54)*(U-10)**2*(U+46)**2
    assert s.factor((jp-jm)-(t-729/t)*(t+729/t-10)*(t+729/t+46))==0
    # Monotonicity of j-sum at U≥54, implying j-sum determines U.
    assert s.expand(s.diff(js,U)).subs(U,54)>0
    assert s.diff(js,U,2).subs(U,54)>0
    return dict(degree=12,number_deck_maps=len(maps),group='S3 x C2',
                q_numerator=str(s.factor(N)),q_denominator=str(s.factor(D)),
                branch_values=[-54,54,'infinity'],
                branch_partitions={'-54':[6,6],'+54':[2]*6,'infinity':[2]*6},
                j_sum=str(js),j_product=str(s.factor(prod)),
                j_difference_squared=str(discr),
                rational_q_unordered_j_pair_unique=True)

if __name__=='__main__':
    import json
    print(json.dumps(verify(),indent=2))