"""Check an exceptional sextic observable by direct symbolic differentiation.

Requires Python 3 and SymPy. Run python verify_weight_four.py.
The calculation takes place in Q[t]/(2842*t**2 - 53565*t - 245025).
Conventions follow nonlinearhamiltonian's SIXFOLD_JUMP_LOCI_THEOREM.md.
"""

from math import comb

import sympy as sp


p, q, t, u, v = sp.symbols("p q t u v")
relation = sp.Poly(2842 * t**2 - 53565 * t - 245025, t, domain=sp.QQ)


def reduce_coefficient(value):
    return sp.Poly(value, t, domain=sp.QQ).rem(relation).as_expr()


def over_number_field(expression):
    by_monomial = sp.Poly(expression, q, p, u, v)
    return sum(
        reduce_coefficient(coefficient) * q**i * p**j * u**k * v**ell
        for (i, j, k, ell), coefficient in by_monomial.terms()
    )


def derivative_sum(order, left, right):
    return sum(
        (-1)**i * comb(order, i)
        * sp.diff(left, q, order - i, p, i)
        * sp.diff(right, q, i, p, order - i)
        for i in range(order + 1)
    )


def transvectant(order, left, right):
    return over_number_field(derivative_sum(order, left, right))


def main():
    assert relation.is_irreducible
    a = (52*t - 495) / 47
    inverse_t = sp.invert(sp.Poly(t, t, domain=sp.QQ), relation).as_expr()
    k = reduce_coefficient((a + t) * inverse_t / 12)
    h = q**6 + a*q**4*p + t*q**2*p**2 + t*p**3 + u*q + v
    g = p**2 + 6*k*q**2*p + k*q**4
    for level in range(2):
        assert transvectant(3, h, g) == 0
        assert transvectant(5, h, g) == 0
        print(f"Level {level}: T3 = T5 = 0 in the quadratic field")
        g = transvectant(1, h, g)

    obstruction = transvectant(5, h, g)
    expected = sp.Rational(8424000, 94904327) * (529692901*t - 772694505) * q
    assert sp.expand(obstruction - expected) == 0
    assert obstruction != 0
    print("Level 2: T5 =", sp.factor(obstruction))
    print("The coefficient of q is nonzero at both irrational roots, for all u and v.")


if __name__ == "__main__":
    main()
