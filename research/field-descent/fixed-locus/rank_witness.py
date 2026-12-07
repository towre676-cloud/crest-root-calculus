#!/usr/bin/env python3
"""Reconstruct the missing Q-rational generator candidate for character 2 at s=5.

Run with standard Python and assertions enabled. Imports the archived split-cubic
2-descent and formal-coordinate routines restored at eb23d2f.
"""
import sys
from fractions import Fraction
from pathlib import Path

research = next(parent for parent in Path(__file__).resolve().parents
                if (parent / 'recovered' / '2026-12-07').is_dir())
archive = research / 'recovered/2026-12-07/inert17-invariant-prime113-two-closures'
sys.path.insert(0, str(archive))

from basis_witnesses import POINTS, formal_witness, lower
from rank_screen import bounds, elliptic_roots, prod, torsion


def main():
    if not __debug__:
        raise RuntimeError('Run without -O so that every arithmetic check executes.')

    # A line of slope -3/7 through (3,6) on a² + 5b² = 189.
    slope = Fraction(-3, 7)
    a = (3 * (5 * slope**2 - 1) - 60 * slope) / (1 + 5 * slope**2)
    b = 6 + slope * (a - 3)
    h = Fraction(2640, 47)
    assert a*a + 5*b*b == 189
    x = 2*a*a - 128
    assert x - 250 == -10*b*b and x - 16000 == -5*h*h
    y = abs(10*a*b*h)
    assert (x, y) == (Fraction(496000, 47**2), Fraction(1235520000, 47**3))

    roots = tuple(sorted(elliptic_roots(5, 2)))
    assert roots == (-128, 250, 16000) and y*y == prod(x-e for e in roots)
    POINTS[5, 2] = [(496000, 47, 1235520000)]
    for twist in (1, 2):
        upper = bounds(elliptic_roots(5, twist))['rank_upper']
        proof = lower(5, twist)
        assert upper == proof['rank_lower'] == 1
        if twist == 2:
            signature = proof['points'][0][-1]
            assert signature == (2, -10, -5) and signature not in torsion(roots)
        print('twist', twist, 'rank', upper, 'torsion reductions', proof['torsion_reductions'])

    receipt = formal_witness(5, 2, 1, p=11, m=24)
    assert receipt['invertible'] and receipt['smooth']
    coords = [(x['v_t'], x['log_over_p'] % 11, x['height_mod_p2'])
              for x in receipt['basis']]
    assert coords == [(1, 5, 22), (1, 1, 99)]
    print('x =', x, 'y =', y)
    print('rank over Q(sqrt(2)) = 2')
    print('(valuation, coordinate mod 11, height mod 121)', coords)


if __name__ == '__main__':
    main()
