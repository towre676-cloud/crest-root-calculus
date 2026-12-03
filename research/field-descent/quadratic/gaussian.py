"""Exact Gaussian arithmetic for the seed-62 pilot. Python standard library only."""
from fractions import Fraction as Q
from math import lcm
from typing import NamedTuple

class Z(NamedTuple):
    a: Q
    b: Q = Q(0)

    def __add__(self, other):
        c,d = as_z(other)
        return Z(self.a+c, self.b+d)
    __radd__ = __add__

    def __neg__(self):
        return Z(-self.a,-self.b)

    def __sub__(self, other):
        return self+(-as_z(other))

    def __rsub__(self, other):
        return as_z(other)+(-self)

    def __mul__(self, other):
        c,d = as_z(other)
        return Z(self.a*c-self.b*d, self.a*d+self.b*c)
    __rmul__ = __mul__

    def __truediv__(self, other):
        c,d = as_z(other)
        return self*Z(c,-d)*Q(1,c*c+d*d)

    def __pow__(self, n):
        assert n >= 0
        result = Z(1)
        base = self
        while n:
            if n%2:
                result *= base
            base *= base
            n //= 2
        return result

    def mod(self, modulus):
        return Z(*(v.numerator*pow(v.denominator,-1,modulus)%modulus for v in self))

def as_z(a):
    return a if isinstance(a,Z) else Z(a)

def primitive(x):
    den = Z(lcm(x.a.denominator,x.b.denominator))
    num = x*den
    # Gaussian Euclidean division using integer arithmetic throughout.
    a,b,c,d=map(int,(*num,*den))
    while c or d:
        norm=c*c+d*d
        u=(a*c+b*d+norm//2)//norm
        v=(b*c-a*d+norm//2)//norm
        a,b,c,d=c,d,a-u*c+v*d,b-u*d-v*c
    g=Z(a,b)
    u,v=num/g,den/g
    assert all(n.denominator==1 for n in (*u,*v)) and u/v==x
    return u,v

def F(x):
    return x**3-470*x**2+15552*x+373248

def add(P,T):
    if P is None:
        return T
    if T is None:
        return P
    x,y = P
    u,v = T
    if x==u and y==-v:
        return None
    slope = (3*x*x-940*x+15552)/(2*y) if x==u else (v-y)/(u-x)
    a = slope*slope+470-x-u
    b = slope*(x-a)-y
    assert b*b == F(a)
    return a,b

def mul(n,P):
    result = None
    while n:
        if n%2:
            result = add(result,P)
        n //= 2
        if n:
            P = add(P,P)
    return result

G = (Z(-9),Z(441))
H = (Z(304),Z(0,3200))

def digits(P,p,depth=1):
    x,y=P
    u,v=primitive(x)
    assert v.mod(p**(2*depth))==Z(0)
    t=((-x/y)/(p**depth)).mod(p)
    assert t != Z(0)
    modulus=p**(2*depth)
    h=Z(1)
    for bit in bin(p*p-1)[2:]:
        h=(h*h).mod(modulus)
        if bit=='1':
            h=(h*u.mod(modulus)).mod(modulus)
    digit=((1-h)/(p**(2*depth-1))).mod(p)
    return t,digit

if __name__=='__main__':
    for P in [G,H,add(G,H),add(G,mul(2,H))]:
        print(digits(mul(12,P),11))
