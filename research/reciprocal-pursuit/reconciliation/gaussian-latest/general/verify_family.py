"""Check the complete lists for examples in the uniform Gaussian-quintic family."""

from sympy import I, Poly, QQ_I, Rational

from gaussian_pullback import X, LEVELS, census, pair


DEFAULT_EXPONENTS = tuple(range(1, 31))


def predicted_count_and_height_squared(m):
    if m == 1:
        return 15, 81
    if m == 3:
        return 13, 4
    if m % 2 == 0:
        return 12, 1
    return 11, 1


def expected_affine_points(m):
    levels = [(x, 1) for x in (0, 1, -1, I, -I)]
    if m == 1:
        levels.extend(((8, 181), (Rational(7, 9), Rational(173, 243))))
    if m == 3:
        levels.append((2, 181))
    return {
        (tuple(pair(Rational(x) if isinstance(x, int) else x)),
         tuple(pair(sign * Rational(y))))
        for x, y in levels
        for sign in (1, -1)
    }


def verify(exponents=DEFAULT_EXPONENTS):
    quintic = Poly(X**5 - X + 1, X, domain=QQ_I)
    assert quintic.discriminant() == 19 * 151
    assert Poly(X**5 - X + 1, X, modulus=5).is_irreducible
    assert quintic.eval(0) == 1
    assert all(quintic.eval(x) == y**2 for x, y in LEVELS)
    assert (I * (1 + I)**6).expand() == 8
    assert 6 not in {j*j % 7 for j in range(7)}

    units = (1, -1, I, -I)
    unit_roots = {}
    for m in (1, 2, 3, 6):
        unit_roots[m] = {
            (z * (1 + I)**(6//m)).expand()
            for z in units
            if (z**m - I).expand() == 0
        }
    assert unit_roots == {1: {8}, 2: set(), 3: {2}, 6: set()}

    rows = []
    for m in exponents:
        if not isinstance(m, int) or m < 1:
            raise ValueError("Every exponent must be a positive integer")
        numerator = Poly(X**m, X, domain=QQ_I)
        result = census(numerator, Poly(1, X, domain=QQ_I))
        count, height_squared = predicted_count_and_height_squared(m)
        assert result["count"] == count
        assert result["max_x_height_squared"] == height_squared
        affine = {
            (tuple(row["x"]), tuple(row["y"]))
            for row in result["points"]
            if row["x"] != "infinity"
        }
        assert affine == expected_affine_points(m)
        infinite = [row for row in result["points"] if row["x"] == "infinity"]
        if m % 2:
            assert len(infinite) == 1
            assert infinite[0]["kind"] == "ramified above base infinity"
        else:
            assert len(infinite) == 2
            assert {tuple(row["normalized_ordinate"]) for row in infinite} == {
                ("1", "0"), ("-1", "0")
            }
        polynomial = Poly(X**(5*m) - X**m + 1, X, domain=QQ_I)
        assert polynomial.gcd(polynomial.diff()).degree() == 0
        rows.append({
            "exponent": m,
            "genus": (5*m - 1)//2,
            "point_count": count,
            "max_x_height_squared": height_squared,
        })
    return {"quintic_and_unit_identities": "verified", "family_examples": rows}


if __name__ == "__main__":
    import json
    print(json.dumps(verify(), indent=2))
