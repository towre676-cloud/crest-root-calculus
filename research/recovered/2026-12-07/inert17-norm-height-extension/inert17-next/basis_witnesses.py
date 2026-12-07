"""Rank lower bounds and formal-log / norm-height basis witnesses, exact rational arithmetic."""
from rank_screen import *
from fractions import Fraction as Q
from math import gcd
from functools import reduce

POINTS={(13,-1):[(-1356165,1,2118137868),(-294060,1,549869892)],(13,3):[(13733616,1,21026912400)],(3,1):[(272,1,1960)],(3,2):[(474,1,2940)],(3,-2):[(891,1,33075)],(3,-1):[(78,1,1470)],(3,13):[(4131,1,145530)],(5,-2):[(-10897,1,773955)],(5,-1):[(820,1,79380)],(5,1):[(12032,1,762048)],(5,-13):[(-18824,1,5366088)],(7,1):[(128,1,73960)],(7,13):[(973336,1,98179536)]}

def card(E,p):
    return 1+sum(1 if (n:=prod(x-e for e in E)%p)==0 else 2 if pow(n,(p-1)//2,p)==1 else 0 for x in range(p))

def torsion_certificate(E):
    bad=bounds(E)['primes'];rows=[]
    for p in range(3,100,2):
        if prime_factors(p)!=[p] or p in bad:continue
        rows.append((p,card(E,p)))
        if len(rows)>1 and gcd(*(n for p,n in rows))==4:break
    assert gcd(*(n for p,n in rows))==4
    return rows

def lower(s,c):
    E=tuple(sorted(elliptic_roots(s,c)));rs=torsion_certificate(E);span=set(torsion(E));pts=[]
    assert len(span)==4
    for x,b,y in POINTS.get((s,c),[]):
        assert y*y==prod(x-e*b*b for e in E)
        cl=tuple(sf(x-e*b*b) for e in E);assert cl not in span
        pts.append((x,b,y,cl));span|={tuple(sf(a*b) for a,b in zip(cl,k)) for k in span}
    return {'rank_lower':len(span).bit_length()-3,'torsion_reductions':rs,'points':pts}

def coeff(E):return -sum(E),sum(E[i]*E[j] for i in range(3) for j in range(i)), -prod(E)

def add(P,Q0,E):
    if P is None:return Q0
    if Q0 is None:return P
    x,y=P;u,v=Q0;a,b,c=coeff(E)
    if x==u:
        if y==-v:return None
        m=(3*x*x+2*a*x+b)/(2*y)
    else:m=(v-y)/(u-x)
    w=m*m-a-x-u;z=m*(x-w)-y
    assert z*z==prod(w-e for e in E)
    return w,z

def times(P,n,E):
    R=None
    while n:
        if n&1:R=add(R,P,E)
        n//=2
        if n:P=add(P,P,E)
    return R

def vp(x,p):
    if not x:return 10**8
    x=Q(x);return val(x.numerator,p)[0]-val(x.denominator,p)[0]

def mod(x,M):
    x=Q(x);return x.numerator*pow(x.denominator,-1,M)%M

def logu(x,p,k=5):
    M=p**k;h=(pow(x,p-1,M)-1)%M
    assert h%p==0
    return sum((-1)**(j+1)*pow(h,j,M)*pow(j,-1,M) for j in range(1,k))*pow(p-1,-1,M)%M

def formal_witness(s,d,c,p=11,m=24):
    E=tuple(sorted(elliptic_roots(s,c)));a,b,cc=coeff(E);ct=sf(c*d);Et=tuple(sorted(elliptic_roots(s,ct)));ratio=Q(ct,c*d)
    assert ratio.numerator==1 and isqrt(ratio.denominator)**2==ratio.denominator
    # Et is the d-twist of E, followed by scaling X by lambda^2, Y by lambda^3.
    lam=isqrt(ratio.denominator)
    assert pow(d%p,(p-1)//2,p)==p-1 and p not in bounds(E)['primes'] and card(E,p)==p+1 and m%(p+1)==0
    M=p**6;out=[]
    for k,tw,R in [(0,c,E),(1,ct,Et)]:
        A,B,C=POINTS[s,tw][0];X,Y=times((Q(A,B*B),Q(C,B**3)),m,R)
        if k:X,Y=X*lam**2/d,Y*lam**3/d**2 # Y is coefficient of sqrt(d)
        assert Y*Y*(d if k else 1)==prod(X-e for e in E)
        checks=[]
        for q in bounds(E)['primes']:
            vx=vp(X,q);der=vp(3*X*X+2*a*X+b,q);vy2=vp(4*Y*Y*(d if k else 1),q)
            checks.append([q,vx,der,vy2])
        smooth=all(vx<0 or der==0 or vy2==0 for q,vx,der,vy2 in checks)
        t=-X/Y/(d if k else 1) # t=-X/(Y sqrt(d)), coefficient in sqrt(d)
        assert vp(t,p)>=1
        z=(mod(t,M)+mod(Q(a,3)*t**3*(d if k else 1),M))%M
        assert z%p==0
        z4=pow(z,4,M)*(d*d if k else 1)%M
        numerator=abs(X.numerator);assert numerator%p
        H=(2*logu(numerator,p)+mod(Q(b,3),M)*z4)%p**5
        assert H%p==0
        out.append(dict(smooth=smooth,smooth_checks=checks,log_over_p=z//p,height=H,height_mod_p2=H%(p*p),v_t=vp(t,p)))
    return dict(key=[s,d,c],p=p,m=m,basis=out,invertible=all(i['v_t']==1 for i in out),smooth=all(i['smooth'] for i in out))

if __name__=='__main__':
    ranks={f'{s},{c}':lower(s,c) for s,c in POINTS}
    jobs=[(3,2,1),(3,2,-2),(5,2,-2),(3,13,1),(5,13,-13),(7,13,1)]
    result=[]
    for key in jobs:
        for m in (24,48,72,120,240):
            b=formal_witness(*key,m=m)
            if b['smooth'] and b['invertible']:break
        result.append(b);print(key,b['m'],b['smooth'],b['invertible'],[(j['log_over_p']%11,j['height_mod_p2']) for j in b['basis']],flush=True)
    json.dump({'ranks':ranks,'norm_height_bases':result},open('basis_results.json','w'),indent=2)
