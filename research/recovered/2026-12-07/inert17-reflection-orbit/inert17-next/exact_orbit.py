"""Verify the newly recovered six-abscissa, twelve-point orbit exactly."""
from real_cover import EL,FORMS,norm
from fractions import Fraction as Q
from math import isqrt
from functools import reduce
from operator import mul as imul
import json

def elt(a,b=0):return Q(a),Q(b)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def conj(x):return x[0],-x[1]
def inv(x):
    n=norm(x);assert n;return x[0]/n,-x[1]/n
def div(x,y):return mul(x,inv(y))
def powr(x,n):return reduce(mul,[x]*n,elt(1))
def F(v):return reduce(mul,(add(mul(elt(a),v),elt(b)) for a,b in FORMS),elt(1))
def f(x):return reduce(mul,(add(elt(a),mul(elt(b+3*a),x)) for a,b in FORMS),elt(1))
def rho(v,w):
    z=add(elt(1),neg(v));return inv(z),neg(div(w,powr(z,3)))
def refl(v,w):return add(elt(1),neg(v)),w

def sqrtq(n):
    if n<0:return None
    a,b=isqrt(n.numerator),isqrt(n.denominator)
    return Q(a,b) if a*a==n.numerator and b*b==n.denominator else None

def sqrtK(x):
    a,b=x
    if not b:
        r=sqrtq(a);s=sqrtq(a/2)
        return elt(r) if r is not None else elt(0,s) if s is not None else None
    n=sqrtq(norm(x))
    if n is None:return None
    for h in (n,-n):
        r=sqrtq((a+h)/2)
        if r:
            y=elt(r,b/(2*r));assert powr(y,2)==x;return y
    return None

def path(v):
    forms=[add(mul(elt(a),v),elt(b)) for a,b in FORMS];out=[]
    for h in forms:
        val=div(h,forms[-1]);found=[i for i,e in enumerate(EL) if sqrtK(div(val,elt(*e))) is not None];assert len(found)==1;out.append(found[0])
    return out

def fmt(x):return [str(x[0]),str(x[1])]
if __name__=='__main__':
    v=elt(Q(1,2),Q(1,4));w=elt(0,Q(49,16));assert powr(w,2)==F(v)
    P=(v,w);orbit=[];paths=[];pts=set()
    for _ in range(3):
        for v,w in [P,refl(*P)]:
            assert powr(w,2)==F(v)
            x=inv(add(v,elt(-3)));y=mul(w,powr(x,3));assert powr(y,2)==f(x);assert x[1]!=0
            for sign in [y,neg(y)]:pts.add((x,sign))
            p=path(v);paths.append(p);orbit.append(dict(v=fmt(v),w=fmt(w),x=fmt(x),y=fmt(y),path=p))
        P=rho(*P)
    assert len(pts)==12 and len(set(tuple(p) for p in paths))==6
    ref=json.load(open('trace_3_2_1.json'));assert {tuple(p) for p in paths}=={tuple(j['path']) for j in ref if j['status']=='open'}
    known=[];num=1
    for a in ['-1/2','-1/3','-1/5','-2/3','-2/7','-3/7','-3/8','0']:
        x=elt(Q(a));y=sqrtK(f(x));assert y is not None;num+=2 if y!=elt(0) else 1;known.append(dict(x=fmt(x),y=fmt(y)))
    assert num==12
    print('known',num,'additional',len(pts),'total lower bound',num+len(pts));print('all 6 open paths realized by orbit');print(json.dumps(orbit,indent=2))
    json.dump(dict(key=[3,2,1],known_rational_x=known,known_count=num,orbit=orbit,additional_count=len(pts),total_lower_bound=num+len(pts)),open('exact_orbit_3_2_1.json','w'),indent=2)
