"""Count rational points on the normalized pair of Pell covers over y^2=x^5-x+1.

For n >= 1 and nonzero rational d,e, the additional equations are
d*z^2 = g(x), e*w^2 = g(M^n(x)). The input theorem is the EM77 census.
Integers and fractions such as -3/2 are accepted for d and e. Python 3.9+.
"""
import argparse
import json
from fractions import Fraction as Q
from math import isqrt

# For each base abscissa, the unique positive ordinate. None denotes infinity.
BASE = [(None,None), (Q(-1),Q(1)), (Q(0),Q(1)), (Q(1),Q(1)),
        (Q(8),Q(181)), (Q(7,9),Q(173,243))]


def g(t):
    return t*(t-5)*(t-10)


def g_prime(t):
    return 3*t*t-30*t+50


def pell_power(n):
    """Return A,B where (1+sqrt(2))^n=A+B*sqrt(2)."""
    if n < 1:
        raise ValueError("The two functions define distinct double covers for n >= 1.")
    def times(u, v):
        a, b = u
        c, d = v
        return (a*c+2*b*d, a*d+b*c)
    result, factor = (1, 0), (1, 1)
    while n:
        if n & 1:
            result = times(result, factor)
        n //= 2
        if n:
            factor = times(factor, factor)
    return result


def rational_square(value):
    return (value >= 0 and isqrt(value.numerator)**2 == value.numerator
            and isqrt(value.denominator)**2 == value.denominator)


def first_term(x):
    """Order and leading coefficient for g(x), in the chosen base parameter."""
    if x is None:
        # At infinity s=x^2/y gives x*s^2 -> 1.
        return -6, Q(1)
    value = g(x)
    return (0, value) if value else (1, g_prime(x))


def second_term(x, a, b):
    """Order and leading coefficient for g((a*x+2*b)/(b*x+a))."""
    if x is None:
        # a/b is in [1,2] for n>=1 and hence never a root of g.
        return 0, g(Q(a,b))
    num, den = a*x+2*b, b*x+a
    if not den:
        return -3, (num/b)**3
    image = num/den
    value = g(image)
    if value:
        return 0, value
    return 1, g_prime(image)*(a*a-2*b*b)/(den*den)


def square_in_field(value, field):
    if field not in ("Q", "Qi"):
        raise ValueError("field must be Q or Qi")
    return rational_square(abs(value) if field == "Qi" else value)


def fibre_size(first, second, field="Q"):
    order1, unit1 = first
    order2, unit2 = second
    if order1%2 == 0 and order2%2 == 0:
        return 4 if square_in_field(unit1, field) and square_in_field(unit2, field) else 0
    if order1%2 and order2%2:
        return 2 if square_in_field(unit1/unit2, field) else 0
    even_unit = unit2 if order1%2 else unit1
    return 2 if square_in_field(even_unit, field) else 0


def census(n, d=Q(1), e=Q(1), field="Q", use_theorem=True):
    d, e = Q(d), Q(e)
    if not d or not e:
        raise ValueError("Both twists must be nonzero.")
    if n < 1 or field not in ("Q", "Qi"):
        raise ValueError("Choose a positive exponent and the field Q or Qi.")
    closed_form = use_theorem and square_in_field(d, field) and square_in_field(e, field)
    if not closed_form:
        a, b = pell_power(n)
    rows = []
    for x, y in BASE:
        if x is not None:
            assert y*y == x**5-x+1
        num_base = 1 if x is None else 2
        if closed_form:
            size = 4 if n == 1 and x is None else 0
        else:
            v1, u1 = first_term(x)
            v2, u2 = second_term(x, a, b)
            size = fibre_size((v1,u1/d),(v2,u2/e),field)
        rows.append(dict(x="infinity" if x is None else str(x),
                         base_points=num_base, lifts_per_base_point=size,
                         rational_points=num_base*size))
    if field == "Qi":
        for x in ("i", "-i"):
            rows.append(dict(x=x,base_points=2,lifts_per_base_point=0,rational_points=0))
    return dict(n=n,d=str(d),e=str(e),field=field,point_count=sum(r["rational_points"] for r in rows),
                fibres=rows)


def point_labels(result):
    """Name every normalized point by base coordinates and signed local branches."""
    from itertools import product
    if not result["point_count"]:
        return []
    n, d, e = result["n"], Q(result["d"]), Q(result["e"])
    a, b = pell_power(n)
    points = []
    def branches(order, unit):
        if order % 2:
            return ["0 (ramified)" if order > 0 else "pole (ramified)"]
        magnitude = abs(unit)
        root = Q(isqrt(magnitude.numerator), isqrt(magnitude.denominator))
        assert root**2 == magnitude
        suffix = "i" if unit < 0 else ""
        return [str(root)+suffix, str(-root)+suffix]
    for row, (x, y) in zip(result["fibres"], BASE):
        if not row["rational_points"]:
            continue
        v1, u1 = first_term(x)
        v2, u2 = second_term(x, a, b)
        # The two branch sets are disjoint. At infinity s=x²/y and z has pole order 3.
        for ordinate, z, w in product(
                ["infinity"] if x is None else [str(y), str(-y)],
                branches(v1, u1/d), branches(v2, u2/e)):
            points.append({"x": row["x"], "y": ordinate,
                           "limit_s3_z" if x is None else "z": z, "w": w})
    assert len(points) == result["point_count"]
    return points


def twist_cutoff(e):
    """Exact factored expression for an exponent bound on all rational lifts."""
    e = Q(e)
    if not e:
        raise ValueError("The twist must be nonzero.")
    t = abs(e.numerator)*e.denominator
    h = max(113, 2*t*t)
    return dict(second_twist=str(e), T=t, height_coefficient=h,
                n_upper_bound=f"4 * 16^54272 * {h}^12800 + {6*(1+2*t)}")


def check():
    import sys
    if not __debug__:
        raise RuntimeError("Run the verifier without Python optimization.")
    assert sum(1 if x is None else 2 for x,y in BASE) == 11
    assert max(x.denominator for x,y in BASE if x is not None) == 9
    assert [row['rational_points'] for row in census(1)['fibres']] == [4,0,0,0,0,0]
    # The pole of M is x=-1, where the first twist -66 gives two rational signs.
    assert census(1, Q(-66), Q(2))['fibres'][1]['rational_points'] == 4
    # Above x=0 the first function ramifies, and g(M(0))=48.
    assert census(1, Q(5), Q(3))['fibres'][2]['rational_points'] == 4
    # Above x=1 and x=8 the two distinct second twists realize their fibres.
    assert census(1, Q(1), Q(714))['fibres'][3]['rational_points'] == 8
    assert census(1, Q(-3), Q(70))['fibres'][4]['rational_points'] == 8
    # Positive square Pell denominators occur only at indices 1 and 7.
    # Positive square half-companion denominators occur only at index 1.
    # Those infinite classifications are Theorems 2.3 and 2.7 in the cited paper.
    assert pell_power(7) == (239,169)
    last = g(Q(239,169))
    assert last.numerator % 239 == 0 and last.numerator % 239**2 != 0
    assert last.denominator % 239 != 0 and all(239 % j for j in range(2,16))
    assert not rational_square(g(Q(2))) and g(Q(1)) == 36
    assert 51**2 < 15**2+49**2 < 52**2  # Gaussian norm of g(i).
    seeds = [(1,0)] + [(x.numerator,x.denominator) for x,y in BASE if x is not None]
    assert max(abs(h*h-2*k*k) for h,k in seeds) == 113
    assert twist_cutoff(Q(3,2))['T'] == 6
    assert twist_cutoff(Q(-11))['height_coefficient'] == 242
    for n in range(1,129):
        a,b = pell_power(n)
        assert a*a-2*b*b == (-1)**n
        for h,k in seeds:
            num,den = a*h+2*b*k, b*h+a*k
            assert num*num-2*den*den == (-1)**n*(h*h-2*k*k)
        tests = ((4,Q(2*b,a)),(8,Q(a+2*b,b+a)),(4,Q(a,b)))
        shortcut = sum(weight for weight,t in tests if rational_square(g(t)))
        assert shortcut == census(n,use_theorem=False)['point_count'] == census(n)['point_count'] == (4 if n == 1 else 0)
    print("Base, ramified and split fibres, and 128 iterates verified.", file=sys.stderr)


def nonzero_fraction(raw):
    try:
        value = Q(raw)
    except (ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("Use an integer or a rational fraction.") from exc
    if not value:
        raise argparse.ArgumentTypeError("Twists must be nonzero.")
    return value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="?", default=1)
    parser.add_argument("--d", type=nonzero_fraction, default=Q(1))
    parser.add_argument("--e", type=nonzero_fraction, default=Q(1))
    parser.add_argument("--points", action="store_true", help="include normalized point coordinates")
    parser.add_argument("--field",choices=["Q","Qi"],default="Q")
    parser.add_argument("--cutoff", action="store_true", help="print the all-index rational twist bound")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.n < 1:
        parser.error("The exponent must be positive.")
    if args.check:
        check()
    result = twist_cutoff(args.e) if args.cutoff else census(args.n, args.d, args.e, args.field)
    if not args.cutoff and args.points:
        result["points"] = point_labels(result)
    print(json.dumps(result,indent=2))
