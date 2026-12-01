#!/usr/bin/env python3
"""Verify exact Frobenius certificates for the d=6 Dickson cubic marks.

Usage: python verify_dickson_pryms.py (Python 3.8+; no external dependency).
The theoretical interpretation, including all infinite-height steps, is in the note.
"""
from math import gcd, isqrt

# k | first and second (good prime, squareclass test prime) | discriminant test prime.
CERTIFICATES = (
    (3, (19, 109), (37, 19), 73),
    (9, (109, 433), (163, 109), 271),
    (27, (163, 811), (487, 163), 1459),
    (81, (487, 2917), (1459, 3889), 5347),
    (243, (1459, 2917), (2917, 1459), 52489),
)


def prime_divisors(n):
    primes = []
    m = n
    for candidate in range(2, isqrt(n) + 1):
        if m % candidate == 0:
            primes.append(candidate)
            while m % candidate == 0:
                m //= candidate
        if candidate * candidate > m:
            break
    if m > 1:
        primes.append(m)
    return primes


def generator(p):
    assert p >= 3 and all(p % a for a in range(2, isqrt(p) + 1))
    factors = prime_divisors(p - 1)
    return next(g for g in range(2, p) if all(pow(g, (p-1)//r, p) != 1 for r in factors))


def cyclotomic_root(N, p):
    assert (p - 1) % N == 0
    root = pow(generator(p), (p-1)//N, p)
    assert pow(root, N, p) == 1
    assert all(pow(root, N//r, p) != 1 for r in prime_divisors(N))
    return root


def legendre(x, p):
    residue = pow(x % p, (p-1)//2, p)
    return -1 if residue == p-1 else residue


def trace_coefficients(k, p):
    N = 6*k
    g = generator(p)
    coeffs = [0]*N
    z = 1
    for h in range(p-1):
        coeffs[h % N] -= legendre(z*z - 6*z + 1, p)
        z = (g*z) % p
    assert z == 1
    # z -> 1/z preserves the quadratic character: the trace is real.
    assert all(coeffs[i] == coeffs[-i % N] for i in range(N))
    return coeffs


def value(coeffs, root, q):
    answer = 0
    for c in reversed(coeffs):
        answer = (answer*root + c) % q
    return answer


def dickson(k, x, p):
    d0, d1 = 2, x
    for _ in range(1, k):
        d0, d1 = d1, (x*d1 - d0) % p
    return d1


def direct_trace(k, p):
    # For two odd-degree models the infinities cancel in #C_k - #C_3k.
    trace = 0
    for x in range(p):
        D = dickson(k, x, p)
        triple = (D**3 - 3*D) % p
        trace += legendre((x*x-4)*(D-6), p) - legendre((x*x-4)*(triple-6), p)
    return trace



def rational_trace(coeffs):
    # Sum all conjugates in the maximal real cyclotomic field. For a real
    # element this is half the sum over all primitive complex characters.
    N = len(coeffs)
    factors = prime_divisors(N)
    total = 0
    for k, c in enumerate(coeffs):
        # Ramanujan sum c_N(k) = sum_{d | gcd(N,k)} d*mu(N/d).
        ramanujan = 0
        for mask in range(1 << len(factors)):
            rad, sign = 1, 1
            for index, q in enumerate(factors):
                if mask & (1 << index):
                    rad *= q
                    sign *= -1
            divisor = N // rad
            if k % divisor == 0:
                ramanujan += sign * divisor
        total += c * ramanujan
    assert total % 2 == 0
    return total // 2

def ordinary_and_subfield_checks(k, p, q):
    N = 6*k
    wp = cyclotomic_root(N, p)
    coeffs = trace_coefficients(k, p)
    # A nonzero trace at one p-place rules out any real power of Frobenius.
    assert value(coeffs, wp, p) != 0
    assert rational_trace(coeffs) == direct_trace(k,p)
    w = cyclotomic_root(N, q)
    a = 1+2*k
    assert a % N not in (1,N-1) and pow(a,3,N)==1
    t = value(coeffs, w, q)
    u = value(coeffs, pow(w,a,q), q)
    d, e = (t*t - 4*p) % q, (u*u - 4*p) % q
    assert legendre(d*e, q) == -1
    return coeffs, (d,e)


def discriminant_norm(k, p, coeffs, q, reps):
    w = cyclotomic_root(6*k, q)
    n = 1
    for r in reps:
        t = value(coeffs, pow(w,r,q), q)
        n = n*(t*t - 4*p) % q
    return n


def quadratic_trace(k, p):
    # Independent point counts over F_{p^2} = F_p[b]/(b^2 - n).
    n = next(i for i in range(2, p) if legendre(i, p) == -1)
    signs = [legendre(i, p) for i in range(p)]
    j, m = 0, k
    while m > 1:
        m, remainder = divmod(m, 3)
        assert remainder == 0
        j += 1

    def cubic(x, y):
        return x*(x*x + 3*n*y*y - 3) % p, y*(3*x*x + n*y*y - 3) % p

    def quadratic_sign(x, y):
        return signs[(x*x - n*y*y) % p]

    answer = 0
    for x in range(p):
        for y in range(p):
            # The quadratic character in F_{p^2} is Legendre on its norm.
            common = quadratic_sign(x*x + n*y*y - 4, 2*x*y)
            u,v = x,y
            for _ in range(j):
                u,v = cubic(u,v)
            U,V = cubic(u,v)
            answer += common*(quadratic_sign(u-6,v) - quadratic_sign(U-6,V))
    return answer


def predicted_quadratic_trace(k, p, coeffs):
    product = [0]*len(coeffs)
    for i,a in enumerate(coeffs):
        for j,b in enumerate(coeffs):
            product[(i+j) % len(coeffs)] += a*b
    return rational_trace(product) - 2*k*p


def check_shift_seven():
    for p in (7,11):
        assert 1+sum(1+legendre(x*(x+4)*(x-5),p) for x in range(p)) == 8
    bad_squares = {a*a % 8 for a in range(8)}
    assert all((2*u**4-u*u*v*v-10*v**4)%8 not in bad_squares
               for u in range(8) for v in range(8) if (u%2 or v%2))
    square81 = {a*a % 81 for a in range(81)}
    assert all((3*u**4+2*u*u*v*v+27*v**4)%81 not in square81
               for u in range(81) for v in range(81) if (u%3 or v%3))

def run():
    check_shift_seven()
    for k,(p,q),(p2,q2),v in CERTIFICATES:
        N = 6*k
        reps = [r for r in range(1,N//2) if gcd(r,N)==1]
        assert len(reps) == k
        a, test = ordinary_and_subfield_checks(k,p,q)
        b, test2 = ordinary_and_subfield_checks(k,p2,q2)
        if k in (3, 9):
            for good_prime, coeffs in ((p,a), (p2,b)):
                assert predicted_quadratic_trace(k,good_prime,coeffs) == quadratic_trace(k,good_prime)
        norms = discriminant_norm(k,p,a,v,reps), discriminant_norm(k,p2,b,v,reps)
        assert legendre(norms[0] * norms[1], v) == -1
        print(f'k={k:3}  p={p:4},{p2:4}  squareclasses mod {q},{q2}: {test}, {test2}'
              f'  discriminant norms mod {v}: {norms}')
    # Independent small-degree cross-check against the earlier F_19 polynomial.
    p, k = 19, 3
    a = trace_coefficients(k,p)
    # Deliberately no floating-point test in this verifier. Use several auxiliary
    # primes where the coefficient polynomial can be multiplied exactly instead.
    expected = [p**3,2166,1083,204,57,6,1]
    for v in (37,73,109):
        w = cyclotomic_root(6*k,v)
        product = [1]
        for i in (1,5,7):
            t = value(a,pow(w,i,v),v)
            expanded = [0]*(len(product)+2)
            for j,c in enumerate(product):
                expanded[j] += p*c
                expanded[j+1] -= t*c
                expanded[j+2] += c
            product = [c % v for c in expanded]
        assert product == [c % v for c in expected]
    print('All certificates passed.')


if __name__ == '__main__':
    run()
