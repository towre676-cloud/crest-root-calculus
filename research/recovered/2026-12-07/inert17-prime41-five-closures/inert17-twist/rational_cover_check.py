from rank_screen import *
from real_cover import FORMS,solve,transpose
from fractions import Fraction as Q
from basis_witnesses import torsion_certificate
from functools import reduce,lru_cache
from operator import xor
from itertools import product,combinations
from math import prod
BASIS=(-1,2,3,5,7)
EL=[prod(b for j,b in enumerate(BASIS) if k>>j&1) for k in range(32)]

def code(n,p):
    a,b=sqc(n,p)
    if p==2:return a+2*int(b%4==3)+4*int(b in (3,5))
    return a+2*int(b==-1)

def patterns(ix,c,p):
    forms=[FORMS[i] for i in ix];s=set();prec=3 if p==2 else 1;h=code(c,p)
    stack=[(0,0,0),(1,0,1)]
    while stack:
        ch,z,k=stack.pop();A,B=(z,1) if ch==0 else (1,z)
        vs=[a*A+b*B for a,b in forms];unknown=[i for i,x in enumerate(vs) if not x or val(x,p)[0]+prec>k]
        if len(unknown)>1:
            assert k<20
            stack.extend((ch,z+i*p**k,k+1) for i in range(p));continue
        cs=[0 if i in unknown else code(x,p) for i,x in enumerate(vs)];r=reduce(xor,cs,h)
        if unknown:cs[unknown[0]]=r
        elif r:continue
        s.add(tuple(x^cs[-1] for x in cs[:-1]))
    return s

def constraints(ix,c,bound):
    fs=[FORMS[i] for i in ix];roots=sorted(Q(-b,a) for a,b in fs)
    ss=[roots[0]-1,roots[-1]+1]+[(a+b)/2 for a,b in zip(roots,roots[1:])];P=set()
    for z in ss:
        v=[int(a*z+b<0) for a,b in fs]
        if sum(v)%2==int(c<0):P.add(tuple([sum((x^v[-1])<<i for i,x in enumerate(v[:-1]))]))
    yield 'real',(1,),P
    for p in range(2,bound+1):
        if prime_factors(p)!=[p]:continue
        width=3 if p==2 else 2
        yield p,transpose([code(a,p) for a in BASIS],width),{transpose(t,width) for t in patterns(ix,c,p)}

@lru_cache(None)
def cover(c):
    ix=tuple(range(6));rows,trace=solve(constraints(ix,c,47),n=5,width=5)
    return [p+(0,) for p in rows]

@lru_cache(None)
def quartic(ix,h):
    a,b=FORMS[ix[-1]];terms=[(u,a*t-b*u) for u,t in (FORMS[i] for i in ix[:-1])]
    L=a*h*prod(t for u,t in terms);E=tuple(-L*u//t for u,t in terms)
    assert all(-L*u%t==0 for u,t in terms)
    return E,bounds(E)['rank_upper']
if __name__=='__main__':
    for c in [1,2]:
        paths=cover(c);print('c',c,'paths',len(paths));
        for p in paths:
            win=None
            for ix in combinations(range(6),4):
                h=EL[reduce(xor,(p[i] for i in ix),0)];E,r=quartic(ix,h)
                if not r:
                    try:tor=torsion_certificate(E)
                    except AssertionError:continue
                    win=(ix,h,E,tor);break
            print(p,'rankzero',win)
