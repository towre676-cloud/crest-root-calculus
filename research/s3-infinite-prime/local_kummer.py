"""Exact rational/local 2-Kummer arithmetic for split cubic y²=∏(x-e_i).

Finite computations are over rational numbers and parity/residue fields. A
complete local Kummer image has dimension 3 at 2 and 2 at odd p, because
all three nonzero rational 2-torsion points are defined over Q_p.
"""
from fractions import Fraction
from math import isqrt


def primes_of(n):
    n=abs(int(n))
    if n==0:raise ValueError('zero')
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p=3 if p==2 else p+2
    if n>1:out.append(n)
    return out


def local_class(value,p):
    value=Fraction(value)
    if value==0:raise ValueError('zero squareclass')
    a,b=value.numerator,value.denominator;valuation=0
    while a%p==0:
        a//=p;valuation+=1
    while b%p==0:
        b//=p;valuation-=1
    if p==2:
        unit=(a*pow(b,-1,8))%8
        # (unit 1,7,5,3) ↔ (0,2,4,6)
        return (valuation&1)|({1:0,7:2,5:4,3:6}[unit])
    unit=(a*pow(b,-1,p))%p
    nonresidue=1 if pow(unit,(p-1)//2,p)==p-1 else 0
    return (valuation&1)|(nonresidue<<1)


def image_2_kummer(x,es,p):
    x=Fraction(x)
    terms=[x-e for e in es]
    if x in es:
        i=es.index(x)
        terms[i]=(x-es[(i+1)%3])*(x-es[(i+2)%3])
    elif local_class(terms[0]*terms[1]*terms[2],p)!=0:
        raise ValueError('x does not lift to E(Qp)')
    size=3 if p==2 else 2
    return local_class(terms[0],p)|(local_class(terms[1],p)<<size)


def pivots(values):
    ret={}
    for value in values:
        x=int(value)
        while x:
            p=x.bit_length()-1
            if p not in ret:ret[p]=x;break
            x^=ret[p]
    return ret


def orthogonal(values,dimension):
    piv=list(pivots(values).values()); vectors=[]
    for v in range(1,1<<dimension):
        if all((v&w).bit_count()%2==0 for w in piv):vectors.append(v)
    return list(pivots(vectors).values())


def squarefree(n):
    n=abs(int(n))
    if n==0:return False
    for p in primes_of(n):
        if n%(p*p)==0:return False
    return True


def sfmask(n,gens):
    n=int(n)
    if n==0:raise ValueError('zero squareclass')
    v=1 if n<0 else 0
    x=abs(n)
    for i,p in enumerate(gens[1:],1):
        while x%p==0:
            x//=p;v^=1<<i
    if isqrt(x)**2!=x:raise AssertionError(('support missing',n,x,gens))
    return v