"""Exact first ordinary-theta discrepancy for two equal-determinant ternary Grams."""
import argparse
from functools import reduce
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path


def cross(u, v):
    return [u[(i+1) % 3] * v[(i+2) % 3] - u[(i+2) % 3] * v[(i+1) % 3]
            for i in range(3)]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def gram_data(matrix):
    if len(matrix) != 3 or any(len(row) != 3 for row in matrix):
        raise ValueError("Expected a symmetric 3 by 3 integer Gram matrix")
    if any(type(matrix[i][j]) is not int or matrix[i][j] != matrix[j][i]
           for i in range(3) for j in range(3)):
        raise ValueError("Expected a symmetric 3 by 3 integer Gram matrix")
    a, u, v = matrix[0]
    _, b, w = matrix[1]
    _, _, c = matrix[2]
    det = a*b*c + 2*u*v*w - a*w*w - b*v*v - c*u*u
    if min(a, a*b-u*u, det) <= 0:
        raise ValueError("Expected a positive definite Gram matrix")
    return a, b, c, u, v, w, det


def theta_level(matrix):
    # N*(2G)^(-1) must have integral entries and even diagonal.
    a, b, c, u, v, w, det = gram_data(matrix)
    diagonal = [b*c-w*w, a*c-v*v, a*b-u*u]
    off_diagonal = [v*w-c*u, u*w-b*v, u*v-a*w]
    return 4*det // reduce(gcd, [4*det, *diagonal, *(2*h for h in off_diagonal)])


def gamma0_index(level):
    result = level
    n = level
    p = 2
    while p*p <= n:
        if n % p == 0:
            result = result // p * (p+1)
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p+2
    if n > 1:
        result = result // n * (n+1)
    return result


def centered_range(radius, shift, scale):
    """Integers t satisfying |scale*t+shift| <= radius."""
    return range(-((radius+shift)//scale), (radius-shift)//scale + 1)


def vectors(matrix, cap):
    """Enumerate the whole ellipsoid in integer slices (both signs, also zero)."""
    a, b, c, u, v, w, det = gram_data(matrix)
    h = b*c - w*w
    coupling = c*u - v*w
    xx = a*c - v*v
    xmax = isqrt(cap*h // det)
    for x in range(-xmax, xmax+1):
        yradius = isqrt(c*(h*cap-det*x*x))
        for y in centered_range(yradius, coupling*x, h):
            remainder = c*cap - (xx*x*x + 2*coupling*x*y + h*y*y)
            shift = v*x + w*y
            for z in centered_range(isqrt(remainder), shift, c):
                n = a*x*x + b*y*y + c*z*z + 2*(u*x*y + v*x*z + w*y*z)
                yield n, (x, y, z)


def successive_minima(matrix):
    # The coordinate basis is an independent triple at this squared radius.
    ceiling = max(matrix[i][i] for i in range(3))
    previous = 0
    cap = min(16, ceiling)
    frame = []
    normal = None
    while True:
        short = sorted((n, v) for n, v in vectors(matrix, cap)
                       if n > previous and v > (0, 0, 0))
        for n, v in short:
            if not frame:
                frame.append((n, v))
            elif len(frame) == 1:
                normal = cross(frame[0][1], v)
                if any(normal):
                    frame.append((n, v))
            elif dot(normal, v):
                frame.append((n, v))
                return [s for s, _ in frame]
        if cap == ceiling:
            break
        previous, cap = cap, min(2*cap, ceiling)
    raise ArithmeticError("Coordinate basis must span the enumeration ellipsoid")


def schiemann_bound(minima):
    # Schiemann's equal-determinant inequalities, for squared successive minima.
    a, b, c = minima
    return min(a-b+3*c, (11*a-6*b+34*c)//13, -a+2*b+2*c,
               (4*a+b+5*c)//3, (-2*a+9*b+3*c)//3, (14*a+9*b+9*c)//9,
               3*c)


def histogram(matrix, cap):
    counts = [0] * (cap+1)
    for n, _ in vectors(matrix, cap):
        counts[n] += 1
    return counts


def discriminate_grams(left, right):
    """Return earliest witness or a certificate of full theta equality."""
    det = gram_data(left)[-1]
    if det != gram_data(right)[-1]:
        raise ValueError("The two child determinants must agree")
    minima = [successive_minima(matrix) for matrix in (left, right)]
    shape = min(map(schiemann_bound, minima))
    level = lcm(theta_level(left), theta_level(right))
    sturm = gamma0_index(level) // 8
    limit = min(shape, sturm)
    certificate = dict(child_determinant=det, squared_minima=minima,
                       schiemann_bound=shape, common_level=level, sturm_bound=sturm)
    previous = 0
    cap = min(16, limit)
    while True:
        lhs, rhs = histogram(left, cap), histogram(right, cap)
        n = next((i for i in range(previous+1, cap+1) if lhs[i] != rhs[i]), None)
        if n is not None or cap == limit:
            last = n if n is not None else cap
            payload = json.dumps([lhs[:last+1], rhs[:last+1]], separators=(',', ':'))
            certificate.update(first_difference=n, counts=[lhs[n], rhs[n]] if n else None,
                               equal_through=last-1 if n else last,
                               prefix_sha256=sha256(payload.encode('ascii')).hexdigest())
            return certificate
        previous = cap
        cap = min(2*cap, limit)


def compare_from_counts(det, left_count, right_count):
    """Compare via coefficient oracles under the realized, square-equal census hypotheses.

    det is the common CHILD Gram determinant. This entry point assumes the two
    children are opposite secants in the same census parent and that quotient
    spectra coincide in all degrees. For arbitrary Gram input use discriminate_grams.
    """
    if type(det) is not int or det <= 0:
        raise ValueError("Expected a positive integer child determinant")
    bound = (det+128)//12 if det >= 800 else (3*det)//8
    queries = 0
    for start in range(0, bound, 12):
        for offset in (5, 8, 9, 12):
            n = start+offset
            if n > bound or isqrt(n)**2 == n:
                continue
            left, right = left_count(n), right_count(n)
            queries += 1
            if left != right:
                return dict(first_difference=n, counts=[left, right], queries=queries,
                            determinant_bound=bound)
    return dict(first_difference=None, counts=None, queries=queries, determinant_bound=bound)


def child_inputs(parent, edges):
    det, a, b, c, u, v, w = parent
    gram = [[a, u, v], [u, b, w], [v, w, c]]
    if gram_data(gram)[-1] != det or len(edges) != 2:
        raise ValueError("Expected a correct parent determinant and two secants")
    normals, children = [], []
    for edge in edges:
        if len(edge) != 2 or any(len(point) != 3 for point in edge):
            raise ValueError("Each secant must list two ternary endpoints")
        normal = cross(*edge)
        pivot = next((i for i, t in enumerate(normal) if t % 3), None)
        if pivot is None:
            raise ValueError("Secant endpoints must span a plane modulo three")
        basis = [[int(i == j) for j in range(3)] for i in range(3)]
        for j in range(3):
            basis[pivot][j] = (3 if j == pivot else
                               (-normal[j]*pow(normal[pivot], -1, 3)) % 3)
        child = [[sum(basis[k][i]*gram[k][l]*basis[l][j]
                      for k in range(3) for l in range(3)) for j in range(3)]
                 for i in range(3)]
        if gram_data(child)[-1] != 9*det:
            raise ArithmeticError("The secant child must have index three")
        normals.append(normal)
        children.append(child)
    return gram, normals, children


def discriminate(parent, edges):
    """Cross-check the full witness prefix in parent and child coordinates."""
    gram, normals, children = child_inputs(parent, edges)
    result = discriminate_grams(*children)
    cap = result["first_difference"] or result["equal_through"]
    parent_counts = [[0]*(cap+1), [0]*(cap+1)]
    for n, v in vectors(gram, cap):
        for side, normal in enumerate(normals):
            if dot(normal, v) % 3 == 0:
                parent_counts[side][n] += 1
    # Compare raw counts. The digest below is solely for portable receipt replay.
    if parent_counts != [histogram(child, cap) for child in children]:
        raise ArithmeticError("Parent restriction and child enumeration disagree")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON object with parent and secants")
    row = json.loads(parser.parse_args().input.read_text())
    print(json.dumps(discriminate(row["parent"], row["secants"]), indent=2))
