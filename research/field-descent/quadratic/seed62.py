"""Seed 62 and 436. Run with Python 3.10+ and assertions enabled."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd,prod,isqrt

def finite_local(b,d,q):
    def val(n):
        k=0
        while n%q==0:n//=q;k+=1
        return k
    def sc(n):
        k=val(n);a=n//q**k
        if q==2:return k%2,(a%8)
        return k%2,(1 if pow(a%q,(q-1)//2,q)==1 else -1)
    def combine(vals):
        unit=prod(u for a,u in vals)
        return sum(a for a,u in vals)%2, unit%8 if q==2 else unit
    extra=3 if q==2 else 1
    depth=max(val(u-v) for u,v in combinations(b,2))+extra
    result=set()
    dsc=sc(d)
    for t in range(q**depth):
        cs=[sc(t-v) if t!=v and val(t-v)<=depth-extra else None for v in b]
        if None in cs:
            assert cs.count(None)==1
            cs[cs.index(None)]=combine([dsc,*[k for k in cs if k is not None]])
        if combine(cs)==dsc:result.add(tuple(cs))
    result.add((dsc,)*len(b))
    if q==2:
        for n,u in product((1,2),(1,3,5,7)):
            cs=tuple(sc(2**n*(u-v*2**n)) for v in b)
            if combine(cs)==dsc:result.add(cs)
    return result,sc

from classes import solve,representative,forms
def rankzero(b):
    S=[2,3,5,7]
    local={q:finite_local(b,1,q) for q in S}
    opts=[{tuple(a for a,u in s) for s in local[q][0]} for q in S]
    survivors=[]
    for sg,vs in product([(1,1,1),(1,-1,-1)],product(*opts)):
        ds=tuple(sg[i]*prod(q**v[i] for q,v in zip(S,vs)) for i in range(3))
        if all(tuple(sc(z) for z in ds) in ls for ls,sc in local.values()):survivors.append(ds)
    assert len(survivors)==4
    print('Kummer upper set',b,sorted(survivors))
def rc(z):
    a,b=z
    assert not a or not b
    return abs(a or 2*b)
def verify():
    assert __debug__
    bs,paths,hist=solve(3,2,17)
    print(hist)
    assert len(paths)==6
    roots=(-208,72,135)
    for path in paths:
        ds=[rc(representative(k,bs)) for k in path]+[1]
        for ix in [(1,2,4,5),(0,1,3,4),(0,2,3,5)]:
            a,b=forms(3)[ix[0]]
            terms=[(u,a*t-b*u) for u,t in (forms(3)[i] for i in ix[1:])]
            L=a*prod(ds[i] for i in ix)*prod(w for u,w in terms)
            R=sorted(-L*u//w for u,w in terms)
            h=Q(R[1]-R[0],roots[1]-roots[0])
            if R[2]-R[0]==h*(roots[2]-roots[0]) and all(isqrt(t)**2==t for t in (h.numerator,h.denominator)):
                print(ds,ix,'scale',h,'shift',R[0]-h*roots[0])
                break
        else:raise AssertionError(ds)
    rankzero(roots)
    rankzero(tuple(sorted(-t for t in roots)))
    for q,n in [(13,12),(17,20)]:
        assert len({x%q for x in roots})==3 and pow(q-1,(q-1)//2,q)==1
        assert 1+sum((y*y-prod(x-r for r in roots))%q==0 for x in range(q) for y in range(q))==n
    assert gcd(12,20)==4
    f=[2]
    for a,b in forms(3):
        f=[a*u+(b+3*a)*v for u,v in zip(f+[0],[0]+f)]
    assert f==[72,1080,6226,17260,23002,11760,0]
    print('finite roots',sorted(Q(-a,b+3*a) for a,b in forms(3) if b+3*a),'plus infinity')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    verify()
