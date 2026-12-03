"""Explicit absolute Weil height bound from an order-three orbit on the seeded family."""
from functools import lru_cache, reduce
from math import gcd,lcm
from fractions import Fraction as F
from sympy import Matrix,integer_nthroot
from rational import p,x

def forms(num,den):
    deg=max(int(num.poldegree()),int(den.poldegree()))
    coeff=[F(str(f.polcoef(i))) for f in (num,den) for i in range(deg+1)]
    clear=lcm(*(v.denominator for v in coeff))
    ints=[int(v*clear) for v in coeff]
    content=reduce(gcd,ints)
    v=[a//content for a in ints]
    return v[:deg+1],v[deg+1:]

def height_factor(num,den):
    A,B=forms(num,den);d=len(A)-1
    cols=[[0]*i+v+[0]*(d-1-i) for v in [A,B] for i in range(d)]
    inverse=Matrix(cols).T.inv()
    middle=[inverse.col(i) for i in (0,2*d-1)]
    M=lcm(*(int(c.q) for v in middle for c in v))
    return max(sum(map(abs,A)),sum(map(abs,B)),*(sum(abs(int(M*c)) for c in v) for v in middle))
    
@lru_cache(None)
def chart(s):
    u=x*(1-x)
    orbit=[p(s),1-p(s),1/p(s),1/(1-p(s)),p(s)/(s-1),p(s-1)/s]
    roots=sorted(set(z*(1-z) for z in orbit))
    cubic=p(1)
    for r in roots:cubic*=x-r
    a,b=cubic.polcoef(3),cubic.polcoef(2)
    num=cubic.deriv()**2-4*cubic*(b+2*a*x)
    h4=height_factor(num,4*a*cubic)
    ts=[x,1/(1-x),(x-1)/x]
    h2=max(height_factor((v*(1-v)).numerator(),(v*(1-v)).denominator()) for v in ts)
    n=h2**15*h4**5
    lo,exact=integer_nthroot(n,18)
    hv=int(lo)+(not exact)
    return roots,h2,h4,hv

@lru_cache(None)
def orbit_input(f):
    for s in range(3,19):
        orb=[F(s),F(1-s),F(1,s),F(1,1-s),F(s,s-1),F(s-1,s)]
        prod=p(f[0])
        for a in orb:
            prod*=x-p(a.numerator)/a.denominator
        if p.subst(p.Polrev(f),x,1/(x-s))*(x-s)**6==prod:
            return s
    raise ValueError('Curve is outside the specified orbit family.')

def elliptic_chart(f,s):
    roots,_,_,_=chart(s)
    D=-f[0]
    cubic=p(1)
    for r in roots:cubic*=x-D*r
    return p.ellinit([0,cubic.polcoef(2),0,cubic.polcoef(1),cubic.polcoef(0)])

@lru_cache(None)
def orbit_ranks(f,disc):
    s=orbit_input(f)
    E=p.ellminimalmodel(elliptic_chart(f,s))
    if disc!=1:E=p.ellminimalmodel(p.elltwist(E,disc))
    return int(p.ellrank(E)[1])

def height_result(f,characters):
    f=tuple(f);s=orbit_input(f)
    ranks=[orbit_ranks(f,k) for k in (1,*characters)]
    if sum(ranks)>1:return None
    _,h2,h4,hv=chart(s)
    return dict(s=s,rank_upper=ranks,quadratic_height_factor=h2,
                duplication_height_factor=str(h4),v_bound=hv,x_bound=(s+1)*hv)

if __name__=='__main__':
    for s in range(3,19):print(s,chart(s)[1:])
