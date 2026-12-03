from square_cover import *
from pathlib import Path
import json,sys,traceback
from concurrent.futures import ProcessPoolExecutor

def kernel(t):
    t=Q(str(t))
    n=t.numerator*t.denominator
    return (-1 if n<0 else 1)*prod(int(q) for q,e in p.factorint(abs(n)).python() if e%2)

def rational(z,d):
    t=p.lift(z)
    a,b=t.polcoef(0),t.polcoef(1)
    if not b:return kernel(a)
    n=a*a-d*b*b
    if not p.issquare(n):return None
    root=p.sqrtint(n.numerator())/p.sqrtint(n.denominator())
    assert root**2==n
    return kernel(2*(a+root))

@lru_cache(None)
def elliptic(s,ix,r):
    f=forms(s)
    a,b=f[ix[0]]
    ls=[(u,a*t-b*u) for u,t in (f[i] for i in ix[1:])]
    L=a*r*prod(d for c,d in ls)
    roots=[-L*c//d for c,d in ls]
    h,t,u=roots
    E=p.ellinit([0,-sum(roots),0,h*t+t*u+u*h,-h*t*u])
    return E,roots,L

@lru_cache(None)
def rankdata(s,ix,r,d):
    E,roots,L=elliptic(s,ix,r)
    T=p.elltwist(E,d if d%4==1 else 4*d)
    def rank(E):
        if p.ellrootno(E)==-1:return False
        return int(p.ellrank(E)[1])==0
    return rank(E),rank(T)
def scan(key,bound=47):
    s,d,c=key
    basis,paths,trace=cover(s,d,c,bound)
    @lru_cache(None)
    def rational_mask(k):
        z=prod((basis[i] for i in bits(k)),start=p(1))
        return rational(z,d)
    records=[]
    for path in paths:
        masks=path+(0,)
        options=[]
        for ix in combinations(range(6),4):
            r=rational_mask(reduce(xor,[masks[i] for i in ix]))
            if r is None:continue
            a,b=rankdata(s,ix,r,d)
            if a or b:options.append((ix,r,int(a)+2*int(b)))
            if a and b:break
        records.append(dict(path=path,options=options))
    return dict(key=key,basis=[str(p.lift(t)) for t in basis],trace=trace,records=records)
