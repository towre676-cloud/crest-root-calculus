"""Elementary exact local 2-Selmer upper bound for split cubics over Q.
No CAS needed. The returned dimension gives rank <= dimension - 2.
"""
from itertools import product
from functools import lru_cache
from math import prod,isqrt
import json,gzip,sys

def prime_factors(n):
    n=abs(n); p=2; out=[]
    assert n
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p=3 if p==2 else p+2
    if n>1:out.append(n)
    return out

def val(n,p):
    assert n
    j=0
    while n%p==0:n//=p;j+=1
    return j,n

def sf(n):
    assert n
    return (-1 if n<0 else 1)*prod(p for p in prime_factors(n) if val(n,p)[0]%2)

def sqc(n,p):
    v,u=val(n,p)
    return (v%2,u%8) if p==2 else (v%2,1 if pow(u%p,(p-1)//2,p)==1 else -1)

def torsion(E):
    return [(1,1,1)]+[tuple(sf((E[i]-E[(i+1)%3])*(E[i]-E[(i+2)%3])) if j==i else sf(E[i]-E[j]) for j in range(3)) for i in range(3)]

@lru_cache(None)
def local(E,p):
    N=max(val(E[i]-E[j],p)[0] for i in range(3) for j in range(i))
    U=(1,3,5,7) if p==2 else range(1,p)
    S={tuple(sqc(x,p) for x in row) for row in torsion(E)}
    # Choose a nearest root. Beyond N+2 (odd p) or N+4 (p=2),
    # other classes have stabilized, and nearest-root valuation parity cycles.
    for i,e in enumerate(E):
        for n in range(N+(5 if p==2 else 3)):
            for u in U:
                ds=[e-f+p**n*u for f in E]
                if not all(ds) or any(val(a,p)[0]>n for a in ds):continue
                if sqc(prod(ds),p)==(0,1):S.add(tuple(sqc(a,p) for a in ds))
    if p==2:
        for u in U:
            ds=[u-4*e for e in E]
            if sqc(prod(ds),2)==(0,1):S.add(tuple(sqc(a,2) for a in ds))
    return S

def bounds(E):
    E=tuple(sorted(E)); assert len(set(E))==3
    ps=sorted({2}|{p for i in range(3) for j in range(i) for p in prime_factors(E[i]-E[j])})
    # At each prime at most the parity masks with even weight and support in the relevant root differences.
    # Include signs +++ and +-- (ordered real roots).
    cands=[(1,1,1),(1,-1,-1)]
    sizes=[]
    for p in ps:
        # use actual local valuation masks, not simply all divisors
        masks={tuple(a[0] for a in row) for row in local(E,p)}
        cands=[tuple(a*p**b for a,b in zip(row,mask)) for row in cands for mask in sorted(masks)]
    sizes.append(len(cands))
    for p in ps:
        L=local(E,p)
        cands=[t for t in cands if tuple(sqc(a,p) for a in t) in L]
        sizes.append(len(cands))
    assert all(t in cands for t in torsion(E))
    assert len(cands)&(len(cands)-1)==0
    return dict(roots=E,primes=ps,sizes=sizes,selmer=cands,rank_upper=len(cands).bit_length()-3)

def elliptic_roots(s,c):
    return tuple(c*r for r in ((s*(s-1))**3,s**3,-(s-1)**3))

if __name__=='__main__':
    for s,d,c in [(13,-3,-1),(12,-3,-1),(7,-7,1),(13,3,-3),(13,-7,-10),(15,5,1)]+[(s,1,-13) for s in [6,8,10,17]]+[(14,1,39)]:
        b1=bounds(elliptic_roots(s,c)); b2=bounds(elliptic_roots(s,sf(c*d))) if d!=1 else b1
        print((s,d,c), 'ranks <=',b1['rank_upper'],b2['rank_upper'],'sizes',b1['sizes'],b2['sizes'],flush=True)
        if (s,d,c)==(13,-3,-1):print('Selmer:',b1['selmer'],b2['selmer'])
