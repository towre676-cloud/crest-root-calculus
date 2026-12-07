#!/usr/bin/env python3
"""Exhaust all reduced branch isomorphisms and available census list transfers.

Usage: python branch_isomorphisms.py
Reads the pinned 991-row census and four published point-list supplements.
Prints all 239-to-1009 matches, allowing restriction from a listed superfield.
"""
import gzip
import hashlib
import json
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import gcd, isqrt, prod
from pathlib import Path


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def adjugate(matrix):
    a, b, c, d = matrix
    return d, -b, -c, a


def primitive(values):
    common = gcd(*values)
    assert common
    if next(x for x in values if x) < 0:
        common = -common
    return tuple(x // common for x in values)


def forms(s):
    return ((1, -s), (1, s-1), (s, -1), (s-1, -s), (s-1, 1), (s, 1-s))


def binary_product(linear_forms):
    # Coefficient at index i multiplies A^i * B^(degree-i).
    values = [1]
    for a, b in linear_forms:
        values = [b*x+a*y for x, y in zip(values+[0], [0]+values)]
    return values


@cache
def roots(s):
    return tuple(primitive((-b, a)) for a, b in forms(s))


def apply(matrix, point):
    a, b, c, d = matrix
    x, y = point
    return primitive((a*x+b*y, c*x+d*y))


def standard_chart(triple):
    """Take the given distinct roots in order to 0, 1, infinity."""
    (x, y), (u, v), (z, w) = triple
    m = ((u*w-v*z)*y, -(u*w-v*z)*x, (u*y-v*x)*w, -(u*y-v*x)*z)
    assert [apply(m, q) for q in triple] == [(0, 1), (1, 1), (1, 0)]
    return m


@cache
def maps(s, t):
    source = roots(s)
    target = roots(t)
    chart = standard_chart(source[:3])
    result = {}
    f = binary_product(forms(s))
    for triple in permutations(target, 3):
        m = primitive(multiply(adjugate(standard_chart(triple)), chart))
        if {apply(m, point) for point in source} != set(target):
            continue
        a, b, c, d = m
        pulled = binary_product([(i*a+j*c, i*b+j*d) for i,j in forms(t)])
        k = Fraction(pulled[-1], f[-1])
        assert k and pulled == [k*co for co in f]
        result[m] = k
    return result


def rational_square(x):
    return (x >= 0 and isqrt(x.numerator)**2 == x.numerator
            and isqrt(x.denominator)**2 == x.denominator)


def characters(pol):
    # Roots of each quartic can be written sqrt(a)+sqrt(b).
    if len(pol) == 2:
        assert list(pol) == [0, 1]
        return {1}
    if len(pol) == 3:
        assert list(pol)[1:] == [0, 1]
        return {1, -pol[0]}
    a, b = {144: (-7, 5), 25: (2, -3), 169: (6, -7), 1: (2, 3)}[pol[0]]
    assert list(pol) == [(a-b)**2, 0, -2*(a+b), 0, 1]
    return {1, a, b, a*b}


def model(row):
    f = row['f']
    s = (Fraction(f[1], f[0]) + 3)/6
    assert s.denominator == 1
    s = int(s)
    scale = Fraction(f[0], (s*(s-1))**2)
    quintic = binary_product([(a*s+b, a) for a,b in forms(s)])
    assert [scale*c for c in quintic] == [*f, 0]
    return s, scale


def load(research):
    path = research / 'field-descent/census.json.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        'ad3b82c9269426287ad433f6ced71f6ef4083c6db33ab41e4dd9816ba66a63bf')
    with gzip.open(path) as stream:
        rows = json.load(stream)
    ids = {(r['seed'], tuple(r['field'])): r for r in rows}
    assert len(ids) == len(rows) == 1248
    assert sum(row['status'] == 'complete' for row in rows) == 991
    folder = research / 'recovered/2026-12-07'
    for base in ('five_completed_rows', 'twist_five_completed_rows',
                 'six_completed_rows', 'two_completed_rows'):
        path, = folder.glob('inert17-*/**/' + base + '.json')
        for r in json.loads(path.read_text())['rows']:
            row = ids[r['seed'], tuple(r['field_polynomial_ascending'])]
            assert row['status'] == 'open' and row['f'] == r['coefficients_ascending']
            row.update(status='overlay', total=r['total_projective'])
    return rows


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    research = next(p for p in Path(__file__).resolve().parents
                    if (p / 'recovered/2026-12-07').is_dir())
    rows = load(research)
    for r in rows:
        r['s'], r['scale'] = model(r)
        r['characters'] = characters(r['field'])
    complete = [r for r in rows if r['status'] in ('complete', 'overlay')]
    open_rows = [r for r in rows if r['status'] == 'open']
    assert (len(complete), len(open_rows)) == (1009, 239)

    shapes = sorted({r['s'] for r in rows})
    assert shapes == list(range(3, 19))
    for s in shapes:
        assert len(maps(s, s)) == 6 and set(maps(s, s).values()) == {1}
        for t in shapes:
            if s != t:
                assert len(maps(s, t)) == (6 if {s, t} == {3, 5} else 0)
    assert maps(5, 3)[1, 1, 2, -1] == -1
    print('16 reduced automorphism groups of order 6; cross-shape pairs: (3,5)')

    matches = set()
    for r in open_rows:
        for z in complete:
            if not r['characters'] <= z['characters']:
                continue
            eligible = False
            for factor in maps(r['s'], z['s']).values():
                scale = z['scale'] * factor / r['scale']
                if any(rational_square(scale/a) for a in z['characters']):
                    eligible = True
                    break
            if eligible:
                assert z['total'] == 24 and r.get('quadratic_target') == [5, 2, 1]
                matches.add((r['seed'], tuple(r['field'])))
    K = (-2, 0, 1)
    L = (1, 0, -10, 0, 1)
    assert matches == {(9,K), (165,K), (9,L), (127,L), (165,L)}
    for seed, field in sorted(matches):
        print('transferable row', seed, field)


if __name__ == '__main__':
    main()
