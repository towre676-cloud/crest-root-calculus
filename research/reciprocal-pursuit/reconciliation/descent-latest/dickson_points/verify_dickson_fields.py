"""Exact finite calculations for Dickson curves over Q(zeta_8)."""
from fractions import Fraction
from itertools import product

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
I = (0, 0, 1, 0)
R = (0, 1, 0, -1)  # sqrt(2)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k * x for x in a)


def times(a, b):
    """Multiplication in Z[z]/(z^4+1)."""
    out = [0] * 4
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            power = i + j
            out[power % 4] += (1 if power < 4 else -1) * u * v
    return tuple(out)


def dickson(s, k):
    previous, current = scale(2, ONE), s
    for _ in range(k):
        previous, current = current, add(times(s, current), scale(-1, previous))
    return previous


def roots_of_right_sides(values):
    squares = {v: [] for v in values}
    for w in product(range(-8, 9), repeat=4):
        rhs = times(w, w)
        if rhs in squares:
            squares[rhs].append(w)
    return squares


def predicted(k):
    result = {(scale(sign * 2, ONE), ZERO) for sign in (-1, 1)}
    if k % 2:
        result.add((ZERO, ZERO))
        return result
    if k % 4 == 2:
        for sign in (-1, 1):
            result.add((ZERO, scale(2 * sign, R)))
            result.add((scale(sign, R), ZERO))
    else:
        for sign in (-1, 1):
            result.add((ZERO, scale(2 * sign, times(I, R))))
        unit = I if k % 8 == 0 else ONE
        for sign, other in product((-1, 1), repeat=2):
            result.add((scale(sign, R), scale(other * 2, unit)))
    return result


def in_field(a, field):
    u, v, w, z = a
    if field == 'Q':
        return v == w == z == 0
    if field == 'Q(i)':
        return v == z == 0
    if field == 'Q(sqrt2)':
        return w == 0 and v == -z
    if field == 'Q(sqrt-2)':
        return w == 0 and v == z
    return True


def main():
    counts = {}
    for p in (17, 41):
        counts[p] = 1 + sum((y*y - x*x*x + 4*x) % p == 0
                            for x, y in product(range(p), repeat=2))
    assert counts == {17: 16, 41: 32}
    assert times(R, R) == scale(2, ONE)
    assert times(I, I) == scale(-1, ONE)
    # For the exceptional target T=2i, the two roots and their real norms.
    epsilon = add(ONE, R)
    z = times(I, epsilon)
    inverse = times(I, add(ONE, scale(-1, R)))
    assert times(z, inverse) == ONE
    assert add(z, inverse) == scale(2, I)
    assert times(z, scale(-1, z)) == times(epsilon, epsilon)
    assert times(epsilon, add(ONE, scale(-1, R))) == scale(-1, ONE)
    target = {ZERO, scale(2, ONE), scale(-2, ONE), scale(2, I), scale(-2, I)}
    for a, b in product((-2, 2), repeat=2):
        target.add(add(scale(a, ONE), scale(b, R)))
    assert len(target) == 9
    # Halving each rational branch point supplies the twelve points of exact order four.
    square_root = {2: R, -2: times(I, R), 4: scale(2, ONE), -4: scale(2, I)}
    half_points = set()
    for root in (-2, 0, 2):
        first, second = [q for q in (-2, 0, 2) if q != root]
        a = square_root[root-first]
        for sign in (-1, 1):
            b = scale(sign, square_root[root-second])
            ab = times(a, b)
            x = add(scale(root, ONE), ab)
            y = times(ab, add(a, b))
            assert times(y, y) == add(times(times(x, x), x), scale(-4, x))
            slope = add(a, b)
            assert times(scale(2, y), slope) == add(scale(3, times(x, x)), scale(-4, ONE))
            assert add(times(slope, slope), scale(-2, x)) == scale(root, ONE)
            assert times(slope, add(x, scale(-root, ONE))) == y
            half_points.update(((x, y), (x, scale(-1, y))))
    assert len(half_points) == 12
    assert target == {ZERO, scale(2, ONE), scale(-2, ONE)} | {x for x, _ in half_points}
    assert Fraction(11, 8)**6 > 6
    assert 2*(Fraction(11, 8)-Fraction(8, 11))**2 < 1
    assert (Fraction(11, 8)+Fraction(8, 11)-1)**2 < 2
    # For k >= 2 the maximum modulus is bounded by sqrt(6)+1/sqrt(6) < 3.
    assert Fraction(49, 6) < 9
    assert 65 < 9**2
    print('Elliptic reductions', counts, 'and twelve halves verified.')
    data = {}
    for k in range(2, 6):
        rhs = {}
        for x in product(range(-2, 3), repeat=4):
            t = dickson(x, k)
            if t in target:
                rhs[x] = times(add(times(x, x), scale(-4, ONE)), t)
        square = roots_of_right_sides(rhs.values())
        actual = {(x, w) for x, value in rhs.items() for w in square[value]}
        assert actual == predicted(k)
        data[k] = len(actual) + (1 if k % 2 else 2)
    assert data == {2: 8, 3: 4, 4: 10, 5: 4}
    print('Exhaustive small degrees over Q(zeta_8):', data)
    fields = ('Q', 'Q(i)', 'Q(sqrt2)', 'Q(sqrt-2)', 'Q(zeta8)')
    for k in range(6, 14):
        reference = predicted(k)
        for x, w in reference:
            assert times(w, w) == times(add(times(x, x), scale(-4, ONE)), dickson(x, k))
        counts = tuple(sum(in_field(x, field) and in_field(w, field) for x, w in reference)
                       + (1 if k % 2 else 2) for field in fields)
        if k % 2:
            expected = (4, 4, 4, 4, 4)
        elif k % 4 == 2:
            expected = (4, 4, 8, 4, 8)
        elif k % 8 == 4:
            expected = (4, 4, 8, 6, 10)
        else:
            expected = (4, 4, 4, 6, 10)
        assert counts == expected
        print('k modulo 8 =', k % 8, 'counts', counts)
    print('All finite checks passed.')


if __name__ == '__main__':
    main()
