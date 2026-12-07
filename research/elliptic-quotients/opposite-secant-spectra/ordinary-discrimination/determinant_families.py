"""Replay exact ordinary shells and same-determinant certificates. Python 3.10+."""
from argparse import ArgumentParser
from itertools import combinations, product
import json
from math import gcd, isqrt
from pathlib import Path

PANEL = (77, 269, 341, 392, 444, 540)
HERE = Path(__file__).resolve().parent


def det(g):
    (a, u, v), (_, b, w), (_, _, c) = g
    return a*b*c + 2*u*v*w - a*w*w - b*v*v - c*u*u


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, column)) for column in zip(*b))
                 for row in a)


def scale(k, a):
    return tuple(tuple(k*x for x in row) for row in a)


def form(q, t):
    h = q*q
    a = 5*h + 36*t
    u = h - 36*t
    return ((a, u, 2*h), (u, a, 2*h), (2*h, 2*h, 8*h))


def intrinsic_first(child):
    """First norm for a child known to belong to the proved scaled families."""
    indices = list(combinations(range(3), 2))
    h = gcd(*(child[i][k]*child[j][l] - child[i][l]*child[j][k]
              for i, j in indices for k, l in indices))
    if not h:
        raise ValueError("This family has nonsingular child Gram matrices.")
    for p in (2, 3, 5):
        while h % p == 0:
            h //= p
    quotient, remainder = divmod(det(child), 720*h*h)
    if remainder:
        raise ValueError("Determinant incompatible with the family.")
    return h, quotient + 3*h


def child_grams(g):
    # Integral bases of x+2y+2z=0 and x+z=0 modulo 3.
    for basis in (((3, 1, 1), (0, 1, 0), (0, 0, 1)),
                  ((3, 0, -1), (0, 1, 0), (0, 0, 1))):
        yield mul(tuple(zip(*basis)), mul(g, basis))


def verify_neighbours(q, t):
    # W matrices: columns span the four 3-neighbours, multiplied by 3.
    w1 = ((9, 0, 0), (0, 3, 2), (0, 0, 1))
    w2 = ((3, 0, 1), (0, 3, 1), (0, 0, 3))
    w3 = ((3, 0, 2), (0, 9, 0), (0, 0, 1))
    w4 = ((9, 6, 2), (0, 3, 2), (0, 0, 1))
    neg_swap = ((0, -1, 0), (-1, 0, 0), (0, 0, -1))
    numer = ((2, -7, -8), (-7, 2, -8), (6, 6, 3))
    change = ((0, -1, -1), (-3, -2, -1), (2, 2, 1))
    g = form(q, t)
    for child in child_grams(g):
        assert intrinsic_first(child) == (q*q, 5*q*q + 36*t)
    assert 9 * det(g) == 1440 * q**4 * (q*q + 18*t)
    for matrix, denom, src, dst, basis_change in (
            (neg_swap, 1, w3, w1, neg_swap), (numer, 9, w4, w2, change)):
        assert mul(tuple(zip(*matrix)), mul(g, matrix)) == scale(denom**2, g)
        assert mul(matrix, src) == scale(denom, mul(dst, basis_change))
        a, b, c = basis_change
        change_det = sum(a[i] * (b[(i+1)%3]*c[(i+2)%3] -
                                 b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
        assert abs(change_det) == 1


def sides(x, y, z):
    return (x + 2*y + 2*z) % 3 == 0, (x + z) % 3 == 0


def shell(q, t, n):
    """Two signed counts, from exact slices in r=x-y, s=x+y, v=4z+s."""
    h = q*q
    # Q = 36t*r^2 mod q. The prime test avoids long empty cross-probes.
    if q > 1 and t % q == 1 and pow(n % q, (q - 1)//2, q) == q - 1:
        return [0, 0]
    counts = [0, 0]
    rmax = isqrt(2*n // (4*h + 72*t))
    for r in range(-rmax, rmax + 1):
        # The r=0 plane has norms divisible by 4.
        if r == 0 and n % 4:
            continue
        remainder = 2*n - (4*h + 72*t)*r*r
        target, residue = divmod(remainder, h)
        if residue:
            continue
        smax = isqrt(target//5)
        for s in range(-smax + (smax+r) % 2, smax+1, 2):
            square = target - 5*s*s
            v = isqrt(square)
            if v*v != square:
                continue
            for signed_v in ((v, -v) if v else (0,)):
                if (signed_v - s) % 4:
                    continue
                left, right = sides((s+r)//2, (s-r)//2, (signed_v-s)//4)
                counts[0] += left
                counts[1] += right
    return counts


def direct_prefix(q, t, cap):
    """Separate check using the parent Gram cofactor box in x,y,z."""
    g = form(q, t)
    (a, u, v), (_, b, w), (_, _, c) = g
    boxes = [isqrt(cap*k // det(g)) for k in (b*c-w*w, a*c-v*v, a*b-u*u)]
    counts = [[0, 0] for _ in range(cap+1)]
    for x, y, z in product(*(range(-n, n+1) for n in boxes)):
        n = a*x*x+b*y*y+c*z*z+2*(u*x*y+v*x*z+w*y*z)
        if n <= cap:
            left, right = sides(x, y, z)
            counts[n][0] += left
            counts[n][1] += right
    return counts


def prime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q)+1))


def collision(primes, k=None):
    """Construct a CRT progression, or verify a supplied member."""
    if not primes or len(set(primes)) != len(primes):
        raise ValueError("Supply distinct primes.")
    if not all(prime(q) and q % 60 == 7 for q in primes):
        raise ValueError("Use primes congruent to 7 modulo 60.")
    residue, modulus = 1, 18
    for value, mod in [(2, 5)] + [(18*q**4, q**5) for q in primes]:
        residue += modulus*((value-residue)*pow(modulus, -1, mod) % mod)
        modulus *= mod
    if k is None:
        k = residue
        # A common positive t and pairwise distinct affine indices are enough.
        while k < max(q**6 for q in primes) or len({
                2*k//q**4 + 3*q*q for q in (1, *primes)}) != len(primes)+1:
            k += modulus
    if k % modulus != residue:
        raise ValueError("The supplied K does not meet the CRT conditions.")
    qs = (1, *primes)
    parameters = []
    norms = []
    for q in qs:
        t, rem = divmod(k//q**4 - q*q, 18)
        assert rem == 0 and k % q**4 == 0 and t >= 0
        assert (t % 5 != 3 if q == 1 else t % (5*q) == 1)
        verify_neighbours(q, t)
        assert 9*det(form(q, t)) == 1440*k
        parameters.append(t)
        norms.append(5*q*q + 36*t)
    assert len(set(norms)) == len(qs)
    matrix = [[shell(q, t, n) for n in norms] for q, t in zip(qs, parameters)]
    assert all(cell == ([0, 2] if i == j else [0, 0])
               for i, row in enumerate(matrix) for j, cell in enumerate(row))
    return {"q": qs, "K": k, "K_modulus": modulus, "K_residue": residue,
            "child_determinant": 1440*k, "t": parameters,
            "first_norms": norms, "counts_at_first_norms": matrix}


def receipt():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    rows = []
    for t in range(16):
        if t % 5 == 3:
            continue
        n = 5 + 36*t
        verify_neighbours(1, t)
        prefix = direct_prefix(1, t, max(n, max(PANEL)))
        assert next(i for i, (a, b) in enumerate(prefix) if a != b) == n
        assert prefix == [shell(1, t, i) for i in range(len(prefix))]
        row = {"t": t, "child_determinant": 1440*(1+18*t), "first": n,
               "first_counts": prefix[n], "frozen_counts": [prefix[i] for i in PANEL]}
        rows.append(row)
    # Independent direct check for the smallest scaled example.
    prefix = direct_prefix(7, 1, 540)
    assert prefix == [shell(7, 1, i) for i in range(541)]
    assert next(i for i, (a, b) in enumerate(prefix) if a != b) == 281
    return {"frozen_panel": PANEL, "ordinary_family": rows,
            "all_admissible_t_separated_by_frozen_panel": [
                row["t"] for row in rows if any(a != b for a, b in row["frozen_counts"])],
            "universal_tail_start_t": 15, "tail_common_counts": rows[-1]["frozen_counts"],
            "same_determinant_examples": [
                collision((7,), k=49**2*67), collision((7, 67)), collision((7, 67, 127))]}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--primes", type=int, nargs="+",
                        help="construct one common determinant for these primes")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    result = collision(tuple(args.primes)) if args.primes else receipt()
    output = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    elif args.primes:
        print(output, end="")
    else:
        assert json.loads(output) == json.loads((HERE/"determinant-families.json").read_text())
        print("Family shells, neighbour isometries, frozen panel and determinant collisions verified.")
