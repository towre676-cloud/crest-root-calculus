"""Exact two-elliptic quotient identities for three open rational-abscissa twists.

C: y^2 = A prod(z^2-r_i^2).
E+: v^2 = A prod(u-r_i^2),         (u,v)=(z^2,y).
E-: w^2 = A prod(1-r_i^2*t),       (t,w)=(1/z^2,y/z^3).
All equations over Q. No Mordell-Weil completeness claim.
"""
from math import isqrt
import json

CASES = {
    "-85": (-85, (273, 28, 15)),
    "-330": (330, (1518, 78, 55)),
    "-2210": (2210, (1518, 78, 55)),
}


def multiply_linear(factors):
    c = [1]
    for a, b in factors:
        out = [0] * (len(c) + 1)
        for i, v in enumerate(c):
            out[i] += a * v
            out[i+1] += b * v
        c = out
    return c


def cubics(A, roots):
    rr = [r*r for r in roots]
    p = [A*v for v in multiply_linear([(-r, 1) for r in rr])]
    q = [A*v for v in multiply_linear([(1, -r) for r in rr])]
    assert p[::-1] == q
    return p, q


def monic_weierstrass(c):
    """For y²=c3*x³+c2*x²+c1*x+c0 set X=c3*x, Y=c3*y."""
    c0,c1,c2,c3 = c
    return [0,c2,0,c1*c3,c0*c3*c3]


def legendre(a, p):
    a %= p
    return 0 if not a else (1 if pow(a, (p-1)//2, p)==1 else -1)


def eval_poly(coeff, x):
    return sum(c * x**i for i,c in enumerate(coeff))


def count_curve(A, roots, p):
    rr=[r*r for r in roots]
    return p+1+legendre(A,p)+sum(
        legendre(A*(z*z-rr[0])*(z*z-rr[1])*(z*z-rr[2]),p)
        for z in range(p))


def count_elliptic(f, p):
    return p+1+sum(legendre(eval_poly(f,x),p) for x in range(p))


def primes(upto):
    for p in range(3,upto+1,2):
        if all(p%q for q in range(3,isqrt(p)+1,2)):
            yield p


def good(p, A, roots):
    rr=[r*r for r in roots]
    return bool(A%p and all(r%p for r in roots)
                and all((rr[i]-rr[j])%p
                        for i in range(3) for j in range(i)))


def is_square(n):
    return n>=0 and isqrt(n)**2==n


def verify(name, bound=200):
    A, roots=CASES[name]
    f,g=cubics(A,roots)
    assert len(set(roots))==3 and all(roots)
    # C(z=0) needs -A to be a rational square; C infinity needs A square.
    assert not is_square(A) and not is_square(-A)
    for r in roots:
        assert eval_poly(f,r*r)==0
        assert sum(g[i]*r**(2*(3-i)) for i in range(4))==0
    good_primes=[]
    for p in primes(bound):
        if not good(p,A,roots):continue
        n=count_curve(A,roots,p)
        n1=count_elliptic(f,p);n2=count_elliptic(g,p)
        assert n==n1+n2-(p+1),(name,p,n,n1,n2)
        good_primes.append(p)
    assert len(good_primes)>=20
    return dict(twist=name,A=A,positive_roots=roots,
                Eplus_cubic_ascending=f,Eminus_cubic_ascending=g,
                Eplus_a_invariants=monic_weierstrass(f),
                Eminus_a_invariants=monic_weierstrass(g),
                good_prime_count=len(good_primes),
                infinity_rational=False,z_zero_rational=False)


def shared_twist():
    a,roots=CASES["-330"]
    b,roots2=CASES["-2210"]
    assert roots==roots2 and a*b==100*7293
    p1,q1=cubics(a,roots);p2,q2=cubics(b,roots)
    good_primes=0
    for p in primes(500):
        if not good(p,a*b,roots): continue
        chi=legendre(7293,p)
        for f,g in ((p1,p2),(q1,q2)):
            assert p+1-count_elliptic(g,p)==chi*(p+1-count_elliptic(f,p))
        good_primes+=1
    assert good_primes >= 80
    return dict(squarefree_twist_character=7293,primes_checked=good_primes)


if __name__ == "__main__":
    print(json.dumps({"models":[verify(name) for name in CASES],
                      "shared_twist":shared_twist()},indent=2))
