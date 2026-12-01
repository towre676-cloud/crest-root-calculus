"""Independent exact checks on the recovered Gaussian basis certificates.

No PARI or numerical heights. Local minimal-model/Tamagawa calculations and
the original Selmer upper bound remain explicitly imported dependencies.
"""
from fractions import Fraction as Q
from math import factorial, isqrt, prod
from pathlib import Path
import importlib.util
import json
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "reconciliation/gaussian-latest"
spec = importlib.util.spec_from_file_location("recovered_rank", SOURCE / "rank/verify_rank_three.py")
rank = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rank)
data = json.loads((SOURCE / "rank/rank-three.json").read_text())
old = json.loads((SOURCE / "basis/selmer_quadrics.json").read_text())
mask2 = json.loads((SOURCE / "basis/mask2-point.json").read_text())
mask4 = json.loads((SOURCE / "basis/mask4-point.json").read_text())
sat = json.loads((SOURCE / "basis/odd-saturation.json").read_text())
c = [rank.elt(a) for a in data["curve_coefficients"]]
points = [tuple(rank.elt(a) for a in p) for p in data["points"]]
zero, one = rank.ZERO, rank.ONE
t = tuple(int(j == 1) for j in range(10))
i = tuple(int(j == 5) for j in range(10))
yelt = rank.sub(t, i)
y = sp.symbols("y")


def scale(a, q):
    return tuple(v * q for v in a)


def parse(expression):
    return [Q(int(z.p), int(z.q)) for z in
            sp.Poly(sp.sympify(expression.replace("^", "**")), y).all_coeffs()]


def convert(expression):
    value = zero
    for q in parse(expression):
        value = rank.add(rank.mul(value, yelt), scale(one, q))
    return value


def power(a, n):
    result = one
    while n:
        if n % 2:
            result = rank.mul(result, a)
        a = rank.mul(a, a)
        n //= 2
    return result


def multiplication_matrix(a):
    return sp.Matrix.hstack(*[sp.Matrix(rank.mul(a, tuple(int(k == j) for k in range(10))))
                             for j in range(10)])


assert all(convert(p) == v for p, v in zip(old["cubic_coefficients"], c))
assert all(convert(p) == v for p, v in zip(mask2["old_weierstrass"], points[1]))
assert all(convert(p) == v for p, v in zip([mask4["x"], mask4["y"]], points[2]))
assert convert("-(y^5-10*y^3+4*y+1)") == rank.mul(i, convert("5*y^4-10*y^2"))
bb = rank.mul(rank.sub(i, t), rank.add(scale(power(i, 3), 4),
     scale(rank.mul(t, power(i, 2)), 3), scale(rank.mul(power(t, 2), i), 2), power(t, 3)))
ce = rank.mul(rank.sub(i, t), rank.add(scale(power(i, 2), 6),
     scale(rank.mul(t, i), 3), power(t, 2)))
dd = rank.mul(rank.sub(i, t), rank.add(scale(i, 4), t))
g = (rank.add(rank.neg(ce), scale(power(bb, 2), Q(1, 4))),
     rank.add(rank.neg(dd), scale(rank.mul(bb, ce), Q(1, 2)), scale(power(bb, 3), Q(-1, 8))))
assert g == points[0]
assert all(a.denominator == 1 for row in c for a in row)

# Exact discriminant norm and minimal polynomial of j in the degree-ten field.
a, b, d = c
discriminant = scale(rank.add(rank.mul(power(a, 2), power(b, 2)),
    scale(power(b, 3), -4), scale(rank.mul(power(a, 3), d), -4),
    scale(power(d, 2), -27), scale(rank.mul(rank.mul(a, b), d), 18)), 16)
dm = multiplication_matrix(discriminant)
assert abs(dm.det()) == 2**40 * 19**6 * 151**6
c4 = scale(rank.sub(power(a, 2), scale(b, 3)), 16)
j = tuple(dm.inv() * sp.Matrix(power(c4, 3)))
jpoly = sp.Poly(multiplication_matrix(j).charpoly().as_expr()).sqf_part().clear_denoms()[1].primitive()[1]
expected_j = [23615200909, -258677075036160, 1123808991101583360,
              -2419421343512820449280, 2581875155668879246622720,
              -1093190592736783984242982912]
assert jpoly.all_coeffs() == expected_j
jvar = jpoly.gens[0]
shift = sp.Poly(jpoly.as_expr().subs(jvar, 2000*jvar+2000), jvar).all_coeffs()
assert abs(shift[0]) > sum(abs(v) for v in shift[1:])

# Exact, rational bounds in the local-height estimate.
r = Q(1, 5000)
e4error = 240*r*(1+4*r+r*r)/(1-r)**5
assert e4error < Q(1, 20)
assert (1-e4error)**3*(1-24*r/(1-r))/r > 4000


def exp_lower(q):
    return sum(q**n/factorial(n) for n in range(41))


assert exp_lower(Q(314, 100)*Q(173, 100)) > 225
assert exp_lower(Q(213, 25)) > 5000
assert (Q(1, 225)+Q(1, 15))/(1-Q(1, 225)) == Q(1, 14)  # Actual r is strictly smaller.
interval_bounds = []
for k in range(10):
    left, right = Q(k, 20), Q(k+1, 20)
    bernoulli = right*right-right+Q(1, 6)
    z = 1/sum((Q(27, 5)*left)**j/factorial(j) for j in range(10))
    log_upper = sum((-1)**(j-1)*z**j/j for j in range(1, 10))
    bound = (Q(27, 5) if bernoulli >= 0 else Q(213, 25))*bernoulli/2-log_upper-Q(1, 14)
    assert bound > Q(-53, 100)
    interval_bounds.append(str(bound))


def log_lower(n):
    q = Q(n-1, n+1)
    return 2*sum(q**(2*j+1)/(2*j+1) for j in range(175))


assert log_lower(2) > Q(69, 100)
assert log_lower(19) > Q(294, 100)
assert log_lower(151) > 5
assert (40*Q(69, 100)+6*Q(294, 100)+30)/6-20*Q(53, 100) == Q(194, 100)
assert 2*33*45*32/Q(19, 10)**3 < 120**2

# Exact eighth-multiple minimal polynomials and the three generator height caps.
M = max(sum(abs(q)*3**(len(coeffs)-j-1) for j, q in enumerate(coeffs))
        for coeffs in map(parse, old["cubic_coefficients"]))
assert M < 10**9
assert max(1+10*M+5*M*M, 4+12*M) < 2**70
assert 10*70*Q(7, 10) < 500 and exp_lower(Q(7, 10)) > 2
height_upper_records = []
for name, point, cap in zip(("G", "P2", "P4"), points, (33, 45, 32)):
    xx = point[0]
    for _ in range(3):
        numerator = rank.add(power(xx, 4), scale(rank.mul(b, power(xx, 2)), -2),
            scale(rank.mul(d, xx), -8), power(b, 2), scale(rank.mul(a, d), -4))
        denominator = scale(rank.add(power(xx, 3), rank.mul(a, power(xx, 2)),
            rank.mul(b, xx), d), 4)
        xx = tuple(multiplication_matrix(denominator).inv()*sp.Matrix(numerator))
    polynomial = sp.Poly(multiplication_matrix(xx).charpoly().as_expr()).sqf_part().clear_denoms()[1].primitive()[1]
    degree = polynomial.degree()
    square_norm = sum(int(v)**2 for v in polynomial.all_coeffs())
    assert square_norm > 0 and 10 % degree == 0
    upper = (Q(10, degree)*Q(square_norm.bit_length(), 2)*Q(7, 10)+Q(500, 3))/64
    assert upper < cap
    height_upper_records.append({"point": name, "minimal_polynomial_degree": degree,
        "squared_coefficient_norm_bit_length": square_norm.bit_length(),
        "exact_canonical_height_upper": str(upper), "claimed_strict_cap": cap})

# Independent group arithmetic for all required odd saturation certificates.
def is_prime(n):
    return n >= 2 and all(n % q for q in range(2, isqrt(n)+1))


def eval_poly(coeffs, root, p):
    value = 0
    for q in coeffs:
        value = (value*root+q.numerator*pow(q.denominator, -1, p)) % p
    return value


field_poly = parse(old["field"])
checks = []
for ell in range(3, 120, 2):
    if not is_prime(ell):
        continue
    rows = sat["ell_to_rows"][str(ell)]
    assert len(rows) == 3
    matrix = []
    for q, yy, N, vector in rows:
        assert is_prime(q) and eval_poly(field_poly, yy, q) == 0
        ii = -(yy**5-10*yy**3+4*yy+1)*pow(5*yy**4-10*yy**2, -1, q) % q
        tt = (yy+ii) % q
        assert (ii*ii+1) % q == 0 and (tt**5-tt+1) % q == 0
        aa, bb, cc = [rank.evaluate(v, q, ii, tt) for v in c]
        pp = [tuple(rank.evaluate(v, q, ii, tt) for v in point) for point in points]
        assert (aa*aa*bb*bb-4*bb**3-4*aa**3*cc-27*cc*cc+18*aa*bb*cc) % q
        assert all((Y*Y-X**3-aa*X*X-bb*X-cc) % q == 0 for X, Y in pp)

        def add(P, Q_):
            if P is None:
                return Q_
            if Q_ is None:
                return P
            x1, y1 = P
            x2, y2 = Q_
            if x1 == x2 and (y1+y2) % q == 0:
                return None
            slope = ((3*x1*x1+2*aa*x1+bb)*pow(2*y1, -1, q) if P == Q_
                     else (y2-y1)*pow(x2-x1, -1, q)) % q
            X = (slope*slope-aa-x1-x2) % q
            return X, (slope*(x1-X)-y1) % q

        def mul(P, n):
            value = None
            while n:
                if n % 2:
                    value = add(value, P)
                P = add(P, P)
                n //= 2
            return value

        count = 1
        for x in range(q):
            v = (x**3+aa*x*x+bb*x+cc) % q
            character = pow(v, (q-1)//2, q)
            count += 1+(0 if v == 0 else 1 if character == 1 else -1)
        assert count == N and N % ell == 0
        images = [mul(P, N//ell) for P in pp]
        anchor = next(k for k, v in enumerate(vector) if v)
        assert vector[anchor] == 1 and images[anchor] is not None
        assert mul(images[anchor], ell) is None
        assert all(mul(images[anchor], a) == images[k] for k, a in enumerate(vector))
        matrix.append(vector)
    assert int(sp.Matrix(matrix).det()) % ell != 0
    checks.append(ell)

result = {
    "status": "all_independent_checks_passed",
    "source_models_and_points_identified_exactly": True,
    "discriminant_norm_recomputed": str(2**40 * 19**6 * 151**6),
    "j_minimal_polynomial_recomputed": expected_j,
    "all_rational_archimedean_bounds_verified": True,
    "conditional_global_height_strict_lower": "1.94, hence 1.9",
    "finite_reduction_rows_independently_recomputed": 3*len(checks),
    "independently_certified_odd_saturation_primes": checks,
    "hermite_index_strict_upper_verified_from_diagonal_caps": 120,
    "eighth_multiple_height_bounds_recomputed": height_upper_records,
    "remaining_imported_arithmetic_dependencies": [
        "Earlier unconditional 2-Selmer rank upper bound 3",
        "Tamagawa numbers 1 and minimal scales at primes over 2, 19, 151"
    ],
}
out = Path(__file__).with_name("recovered-gaussian-independent-results.json")
out.write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps(result, indent=2))
