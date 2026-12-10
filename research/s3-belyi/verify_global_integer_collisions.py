#!/usr/bin/env python3
"""All-integer q>=4 collision theorem: exact divisor proof and finite controls.
The infinite theorem is proved in GLOBAL_INTEGER_COLLISIONS.md, not inferred
from the finite enumeration below.
"""
from fractions import Fraction as Q

def T(q):
    q=Q(q)
    return (q*(q*q-9)/(q*q-1))**2

def U(q):
    t=T(q)
    return t+Q(729)/t

def jpair(q):
    t=T(q)
    return tuple(sorted(((t+27)*(t+3)**3/t,
                         (t+27)*(t+243)**3/t**3)))

def main():
    expected={(4,15),(5,9),(6,7)}
    divisors={v for v in range(1,13) if 12%v==0}
    assert divisors=={1,2,3,4,6,12}
    pairs={(min(3+d,3+12//d),max(3+d,3+12//d)) for d in divisors}
    assert pairs==expected
    seen={}
    duplicates=set()
    for q in range(4,10001):
        j=jpair(q)
        if j in seen:duplicates.add((seen[j],q))
        else:seen[j]=q
        assert q!=Q(3*(q+1),q-3)
        assert U(q)>54
    assert duplicates==expected
    assert len({U(q) for q in range(4,101)})==94
    assert all(jpair(a)==jpair(b) for a,b in expected)
    # Under the explicit S3 generators all positive members >3 are q only.
    for q in (4,5,6,7,9,15,20,37,100,10000):
        vals={Q(q),-Q(q),Q(q+3,q-1),-Q(q+3,q-1),
              Q(q-3,q+1),-Q(q-3,q+1)}
        assert {x for x in vals if x>3}=={q}
    print('PASS: all q>=4 integer collisions exactly (4,15),(5,9),(6,7) by divisors of 12;')
    print('finite independent validation of q=4,...,10000 and 94 unique q=4,...,100 invariant keys')

if __name__=='__main__':main()