"""Odd unramified local square-class images on the six-form projective cover.

At good and bad places this checks the full unit character and valuation parity.
All field elements in the public API are rational coefficient pairs in (1,sqrt(d)).
"""
from fractions import Fraction
from functools import reduce
from itertools import product
from math import lcm, isqrt, prod
from operator import xor


def valuation(x, q):
    if x == 0:
        return float("inf")
    n = 0
    while x % q == 0:
        x //= q
        n += 1
    return n


class OddPlace:
    def __init__(self, d, q, root):
        self.d, self.q, self.root = d, q, root
        assert q > 2 and all(q % n for n in range(2, isqrt(q) + 1)) and d % q
        if root is None:
            assert pow(d % q, (q - 1) // 2, q) == q - 1
        else:
            assert root * root % q == d % q
        self.squares = {i * i % q for i in range(1, q)}

    def integer_code(self, a, b):
        """v mod 2, plus twice the nonsquare bit of the normalized unit."""
        q, d = self.q, self.d
        if self.root is None:
            n = min(valuation(a, q), valuation(b, q))
            assert n < float('inf')
            unit = (a // q**n)**2 - d * (b // q**n)**2
        elif b == 0:
            n = valuation(a, q)
            assert n < float('inf')
            unit = a // q**n
        else:
            # v_q(Norm) bounds either local valuation of an algebraic integer.
            depth = valuation(a*a - d*b*b, q) + 1
            assert depth < float('inf')
            rt, step = self.root, q
            for _ in range(1, depth):
                rt += step * (((d - rt*rt) // step) * pow(2*rt, -1, q) % q)
                step *= q
            value = (a + b*rt) % step
            assert value
            n = valuation(value, q)
            unit = value // q**n
        assert unit % q
        return (n % 2) + 2 * (unit % q not in self.squares)

    def code(self, coefficients):
        a, b = map(Fraction, coefficients)
        den = lcm(a.denominator, b.denominator)
        return self.integer_code(int(a*den), int(b*den)) ^ self.integer_code(den, 0)

    def image(self, forms, c):
        q = self.q
        digits = list(product(range(q), range(q) if self.root is None else range(1)))
        pending = [(False, 0, 0, 0), (True, 0, 0, 1)]
        allowed = set()
        cells = 0
        c_code = self.integer_code(c, 0)
        while pending:
            reciprocal, x, y, level = pending.pop()
            cells += 1
            step = q**level
            values = [(a+b*x, b*y) if reciprocal else (a*x+b, a*y) for a,b in forms]
            unknown = [i for i,(a,b) in enumerate(values) if a % step == b % step == 0]
            if len(unknown) > 1:
                pending.extend((reciprocal, x+i*step, y+j*step, level+1) for i,j in digits)
                continue
            codes = [0 if i in unknown else self.integer_code(a,b) for i,(a,b) in enumerate(values)]
            discrepancy = reduce(xor, codes, c_code)
            if unknown:
                codes[unknown[0]] = discrepancy
            elif discrepancy:
                continue
            allowed.add(tuple(k ^ codes[-1] for k in codes[:-1]))
        return allowed, cells


def path_code(path, basis_codes):
    return tuple(reduce(xor, (code for i,code in enumerate(basis_codes) if mask >> i & 1), 0)
                 for mask in path)


def independent_split_image(forms, c, q):
    """Direct exhaustive P^1(Z/q^k) check, independent of the adaptive partition."""
    delta_valuations = [valuation(a*t-b*u, q) for i,(a,b) in enumerate(forms)
                        for u,t in forms[:i]]
    k = 1 + max(delta_valuations)
    modulus = q**k
    squares = {x*x % q for x in range(1, q)}

    def local(a):
        a %= modulus
        if not a:
            return None
        n = valuation(a, q)
        return (n % 2) + 2 * ((a // q**n) % q not in squares)

    allowed = set()
    ccode = local(c)
    assert ccode is not None
    for reciprocal, length in [(False, modulus), (True, modulus // q)]:
        for i in range(length):
            x,y = (1,q*i) if reciprocal else (i,1)
            codes = [local(a*x+b*y) for a,b in forms]
            assert codes.count(None) <= 1
            failure = reduce(xor, (v for v in codes if v is not None), ccode)
            if None in codes:
                codes[codes.index(None)] = failure
            elif failure:
                continue
            allowed.add(tuple(v ^ codes[-1] for v in codes[:-1]))
    return allowed


def direct_global_controls(forms, c, d, place, allowed):
    """Test the *actual* six ratio classes at every supported rational special point."""
    count = 0
    for x,y in [(2,1),(-1,1),(1,2),(0,1),(1,1),(1,0)]:
        values = [a*x+b*y for a,b in forms]
        w2 = c * prod(values)
        supported = any(t > 0 and isqrt(t)**2 == t for t in [w2,w2*d])
        if supported:
            codes = [place.integer_code(v,0) for v in values]
            assert tuple(k ^ codes[-1] for k in codes[:-1]) in allowed
            count += 1
    return count

def independent_inert_image(forms, c, d, q):
    """Enumerate the two projective charts over the full unramified quotient ring."""
    assert pow(d % q, (q-1)//2, q) == q-1
    k = 1 + max(valuation(a*t-b*u, q) for i,(a,b) in enumerate(forms) for u,t in forms[:i])
    modulus = q**k
    squares = {j*j % q for j in range(1,q)}
    units = {}
    for a,b in product(range(modulus), repeat=2):
        if a or b:
            n = min(valuation(a,q),valuation(b,q))
            norm = (a//q**n)**2 - d*(b//q**n)**2
            units[a,b] = (n%2) + 2*(norm%q not in squares)
    global_code = units[c%modulus,0]
    allowed = set()
    for rev, length in [(False,modulus),(True,modulus//q)]:
        for i,j in product(range(length),repeat=2):
            entries = [(a+b*q*i,b*q*j) if rev else (a*i+b,a*j) for a,b in forms]
            codes = [units.get((a%modulus,b%modulus)) for a,b in entries]
            assert codes.count(None) <= 1
            required = reduce(xor,(v for v in codes if v is not None),global_code)
            if None in codes:
                codes[codes.index(None)] = required
            elif required:
                continue
            allowed.add(tuple(v^codes[-1] for v in codes[:-1]))
    return allowed

def good_unit_image(forms, c, d, q, inert):
    """Stop upon reaching all 16 signs allowed by the product identity."""
    squares = {j*j % q for j in range(1,q)}
    sign_c = 0 if inert or c % q in squares else 2
    allowed = set()
    field_digits = product(range(q),range(q) if inert else range(1))
    def collect(values):
        codes = [None if value % q == 0 else 2*int(value % q not in squares) for value in values]
        assert codes.count(None) <= 1
        forced = reduce(xor,(k for k in codes if k is not None),sign_c)
        if None in codes:
            codes[codes.index(None)] = forced
        elif forced:
            return
        vector = tuple(k ^ codes[-1] for k in codes[:-1])
        assert reduce(xor,vector) == sign_c
        allowed.add(vector)
    visited = 1
    collect([a*a if inert else a for a,b in forms])  # infinity
    for x,y in field_digits:
        if len(allowed) == 16:
            break
        values = [(a*x+b)**2-d*(a*y)**2 if inert else a*x+b for a,b in forms]
        collect(values)
        visited += 1
    return allowed,visited
