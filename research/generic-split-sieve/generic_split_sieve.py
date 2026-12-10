"""Certified finite-height rational-point enumeration for split hyperelliptic curves.

Given *externally proved* B>=1 on H(a/b)=max(abs(a),b), b>0, enumerate
nonbranch Q-points of y^2=A*prod_{j=1}^{2g+2}(u_j*x+v_j), via independent
primitive homogeneous integer linear forms L_j(a,b)=u_j*a+v_j*b.

The supporting prime set is the union of prime divisors of A and of all
2x2 determinants of pairs of linear forms. Outside this support, the
square-condition forces each factor to be a signed supported squareclass
(delta*s^2). Choose two independent forms and solve them exactly for
(a,b). Storage O(sqrt(B)*C_S), join O(B*C_S**2) for fixed input forms.

This utility *does not* certify B itself and does not automatically handle
points at infinity, branches, or curves with roots over extension fields.
Python standard library only, Python>=3.11.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import combinations
from math import gcd, isqrt, prod
from typing import Sequence


@dataclass(frozen=True)
class SplitCurve:
    A: int
    forms: tuple[tuple[int,int], ...]

    def __post_init__(self):
        if self.A == 0 or len(self.forms) < 4 or len(self.forms) % 2:
            raise ValueError('Need a nonzero coefficient and 2g+2 forms, g>=1')
        if any(u == v == 0 or gcd(u,v)!=1 for u,v in self.forms):
            raise ValueError('Linear forms must be primitive')
        if any(ui*vj-uj*vi == 0 for (ui,vi),(uj,vj) in combinations(self.forms,2)):
            raise ValueError('Repeated projective roots: singular split model')


def factor_support(n:int)->tuple[int,...]:
    n=abs(n);out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p=3 if p==2 else p+2
    if n>1:out.append(n)
    return tuple(out)


def bad_primes(curve:SplitCurve)->tuple[int,...]:
    vals=set(factor_support(curve.A))
    for (ui,vi),(uj,vj) in combinations(curve.forms,2):
        vals.update(factor_support(ui*vj-uj*vi))
    return tuple(sorted(vals))


def supported_signed_squares(limit:int, support:Sequence[int])->tuple[int,...]:
    """Every nonzero +/-delta*s² with |value|<=limit and supp(delta) subset S."""
    if limit<1:return ()
    deltas=[1]
    for p in support:
        deltas.extend([p*d for d in deltas if p*d<=limit])
    positive=[]
    for d in deltas:
        positive.extend(d*k*k for k in range(1,isqrt(limit//d)+1))
    assert len(positive)==len(set(positive))
    return tuple(sorted(positive))+tuple(-x for x in sorted(positive))


def best_pair(curve:SplitCurve)->tuple[int,int]:
    """Choose a cheap independent pair; all pairs are valid mathematically."""
    size=[abs(u)+abs(v) for u,v in curve.forms]
    return min(combinations(range(len(curve.forms)),2),key=lambda ij:(size[ij[0]]*size[ij[1]],-abs(curve.forms[ij[0]][0]*curve.forms[ij[1]][1]-curve.forms[ij[1]][0]*curve.forms[ij[0]][1])))


def enumerate_points(curve:SplitCurve, B:int, pair:tuple[int,int]|None=None):
    """Return nonbranch (a,b,Y) with Y²=A*prod L_j(a,b), 1<=b<=B, |a|<=B.

    The corresponding rational point is (x,y)=(a/b,Y/b^(g+1)), with
    +/-Y for Y!=0. Branch points Y=0 omitted; infinity dealt with separately.
    """
    if not isinstance(B,int) or B<1:raise ValueError('B must be positive integer')
    i,j=pair if pair is not None else best_pair(curve)
    if not(0<=i<j<len(curve.forms)):raise ValueError('Bad pair')
    ui,vi=curve.forms[i];uj,vj=curve.forms[j]
    D=ui*vj-uj*vi
    assert D!=0
    S=bad_primes(curve)
    left=supported_signed_squares((abs(ui)+abs(vi))*B,S)
    right=supported_signed_squares((abs(uj)+abs(vj))*B,S)
    seen=set();found=[]
    # Construct modular buckets of y=Lj(a,b) for fast exact integrality.
    # For arbitrary primitive forms this produces a safe superset of valid y.
    g=gcd(ui,abs(D))
    mod=abs(D)//g
    inv=pow(ui//g,-1,mod) if mod>1 else 0
    buckets:dict[int,list[int]]={}
    for y in right:
        buckets.setdefault(y%mod,[]).append(y)
    for x in left:
        # Exact necessary congruence u_i*y == u_j*x (mod D).
        if (uj*x)%g:continue
        residue=((uj*x)//g*inv)%mod if mod>1 else 0
        for y in buckets.get(residue,()):
            num_a=vj*x-vi*y
            num_b=-uj*x+ui*y
            if num_a%D or num_b%D:continue
            a,b=num_a//D,num_b//D
            if not(1<=b<=B and abs(a)<=B and gcd(abs(a),b)==1):continue
            key=a,b
            if key in seen:continue
            seen.add(key)
            values=[u*a+v*b for u,v in curve.forms]
            if 0 in values:continue
            n=curve.A*prod(values)
            if n<0:continue
            Y=isqrt(n)
            if Y*Y==n:found.append((a,b,Y))
    return sorted(found)


def from_integer_roots(A:int, roots:Sequence[int])->SplitCurve:
    return SplitCurve(A,tuple((1,-r) for r in roots))


if __name__=='__main__':
    c=from_integer_roots(6,[-6,-5,-1,1,5,6])
    print('support',bad_primes(c))
    print('rational nonbranch points in H<=20',enumerate_points(c,20))
