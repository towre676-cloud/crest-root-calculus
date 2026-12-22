"""Exact rational Rouché certificates on piecewise affine moving disks."""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb
import re


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _q(x):
    if type(x) is int:
        return Q(x)
    _check(type(x) is str and re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?", x),
           "expected an integer or rational string with positive denominator")
    return Q(x)


@dataclass(frozen=True)
class _G:
    """Gaussian rational, with no conversions through Python complex."""
    re: Q = Q(0)
    im: Q = Q(0)

    def __add__(self, b):
        return _G(self.re+b.re, self.im+b.im)

    def __sub__(self, b):
        return _G(self.re-b.re, self.im-b.im)

    def __mul__(self, b):
        return _G(self.re*b.re-self.im*b.im, self.re*b.im+self.im*b.re)

    def scale(self, r):
        return _G(self.re*r, self.im*r)

    def norm2(self):
        return self.re**2 + self.im**2

    def upper(self):
        return abs(self.re) + abs(self.im)

    def data(self):
        return [str(self.re), str(self.im)]


_ZERO, _ONE = _G(), _G(Q(1))


def _complex(x):
    if type(x) is list:
        _check(len(x) == 2, "expected [real, imaginary]")
        return _G(_q(x[0]), _q(x[1]))
    return _G(_q(x))


def _parse(req):
    required = {"terms", "path", "radius"}
    _check(type(req) is dict and required <= req.keys() <= required | {"max_depth"},
           "expected terms, path, radius and optional max_depth")
    depth = req.get("max_depth", 6)
    _check(type(depth) is int and 0 <= depth <= 10, "max_depth must be 0 through 10")
    r = _q(req["radius"])
    _check(r > 0, "positive radius required")
    _check(type(req["terms"]) is list and 1 <= len(req["terms"]) <= 91, "invalid terms")
    poly = {}
    for term in req["terms"]:
        _check(type(term) is list and len(term) == 3, "term is [z degree, t degree, coefficient]")
        a, b, raw = term
        _check(type(a) is int and type(b) is int and min(a, b) >= 0 and a+b <= 12,
               "nonnegative exponents of total degree at most 12 required")
        coefficient = _complex(raw)
        _check((a, b) not in poly and coefficient != _ZERO, "duplicate or zero term")
        poly[a, b] = coefficient
    _check(any(a for a, _ in poly), "polynomial must depend on z")
    _check(type(req["path"]) is list and 2 <= len(req["path"]) <= 65,
           "expected 2 through 65 path vertices")
    path = []
    for point in req["path"]:
        _check(type(point) is list and len(point) == 2, "vertex is [parameter, centre]")
        path.append((_complex(point[0]), _complex(point[1])))
    return poly, path, r, depth


def _affine(v, w, left, right):
    """Value at midpoint and slope in the local coordinate h in [-1,1]."""
    diff = w-v
    return v+diff.scale((left+right)/2), diff.scale((right-left)/2)


def _accumulate(poly, key, value):
    poly[key] = poly.get(key, _ZERO) + value


def _expand(poly, v, w, left, right):
    """Substitute z=c+dc*h+u, t=t0+dt*h by sparse polynomial products."""
    t, dt = _affine(v[0], w[0], left, right)
    c, dc = _affine(v[1], w[1], left, right)
    out = {}
    for (a, b), coefficient in poly.items():
        terms = {(0, 0): coefficient}
        for step in range(a+b):
            const, slope = (c, dc) if step < a else (t, dt)
            nxt = {}
            for (j, k), p in terms.items():
                _accumulate(nxt, (j, k), p*const)
                _accumulate(nxt, (j, k+1), p*slope)
                if step < a:
                    _accumulate(nxt, (j+1, k), p)
            terms = nxt
        for key, p in terms.items():
            _accumulate(out, key, p)
    return out


def _powers(x, n):
    values = [_ONE]
    for _ in range(n):
        values.append(values[-1]*x)
    return values


def _replay(poly, v, w, left, right):
    """Independent multinomial coefficient formula using interval endpoints."""
    def coordinates(p, q):
        a = p.scale(1-left) + q.scale(left)
        b = p.scale(1-right) + q.scale(right)
        return (a+b).scale(Q(1, 2)), (b-a).scale(Q(1, 2))

    degree = max(a+b for a, b in poly)
    c, dc, t, dt = [_powers(x, degree) for i in (1, 0) for x in coordinates(v[i], w[i])]
    out = {}
    for (a, b), coefficient in poly.items():
        for j in range(a+1):
            for l in range(a-j+1):
                z_part = (coefficient*c[a-j-l]*dc[l]).scale(comb(a, j)*comb(a-j, l))
                for m in range(b+1):
                    value = (z_part*t[b-m]*dt[m]).scale(comb(b, m))
                    _accumulate(out, (j, l+m), value)
    return out


def _leaf(left, right, linear, error, margin):
    return dict(left=str(left), right=str(right), linear=linear.data(), error_upper=str(error),
                margin_squared=str(margin), status="certified" if margin > 0 else "unresolved")


def _conclusion(poly, path, r, complete):
    """Report only consequences forced by the disks and the polynomial degree."""
    if not complete:
        return "unresolved", "unknown", None
    (t0, c0), (t1, c1) = path[0], path[-1]
    if t0 != t1:
        return "certified", "open_path", None
    if c0 == c1:
        relation = "same_root"
    elif (c0-c1).norm2() >= 4*r*r:
        relation = "different_root"
    else:
        return "certified", "unknown", None
    quadratic = {(a, b) for a, b in poly if a >= 2} == {(2, 0)}
    permutation = ([0, 1] if relation == "same_root" else [1, 0]) if quadratic else None
    return "certified", relation, permutation


def build(request: dict) -> dict:
    """Certify strict inequalities over intervals, retaining all unresolved leaves."""
    poly, path, r, depth = _parse(request)
    segments = []
    for v, w in zip(path, path[1:]):
        leaves = []

        def visit(left, right, level):
            coefficients = _expand(poly, v, w, left, right)
            linear = coefficients.pop((1, 0), _ZERO)
            error = sum((a.upper()*r**j for (j, _), a in coefficients.items()), Q(0))
            margin = r*r*linear.norm2() - error*error
            if margin > 0 or level == depth:
                leaves.append(_leaf(left, right, linear, error, margin))
            else:
                mid = (left+right)/2
                visit(left, mid, level+1)
                visit(mid, right, level+1)

        visit(Q(0), Q(1), 0)
        segments.append(leaves)
    complete = all(x["status"] == "certified" for leaves in segments for x in leaves)
    status, relation, permutation = _conclusion(poly, path, r, complete)
    return dict(schema="continuation/1", status=status, endpoint_relation=relation,
                quadratic_permutation=permutation, segments=segments)


def verify(request: dict, result: dict) -> None:
    """Replay the exact bounds with a separate expansion and check full path coverage."""
    poly, path, r, depth = _parse(request)
    _check(type(result) is dict and result.keys() ==
           {"schema", "status", "endpoint_relation", "quadratic_permutation", "segments"}
           and result["schema"] == "continuation/1", "unexpected certificate fields")
    _check(type(result["segments"]) is list and len(result["segments"]) == len(path)-1,
           "one partition required per segment")
    complete = True
    for segment, v, w in zip(result["segments"], path, path[1:]):
        _check(type(segment) is list and 1 <= len(segment) <= 2**depth, "invalid partition")
        pending = [(Q(0), Q(1), 0)]
        cursor = 0
        while pending:
            left, right, level = pending.pop()
            coefs = _replay(poly, v, w, left, right)
            linear = coefs.get((1, 0), _ZERO)
            bound = Q(0)
            for (j, k), value in coefs.items():
                if (j, k) != (1, 0):
                    bound += (abs(value.re)+abs(value.im))*r**j
            gap = (r*linear.re)**2 + (r*linear.im)**2 - bound**2
            if gap <= 0 and level < depth:
                mid = (left+right)/2
                pending.extend([(mid, right, level+1), (left, mid, level+1)])
                continue
            _check(cursor < len(segment) and segment[cursor] == _leaf(left, right, linear, bound, gap),
                   f"incorrect or missing interval [{left}, {right}]")
            cursor += 1
            complete = complete and gap > 0
        _check(cursor == len(segment), "surplus intervals")
    status, relation, permutation = _conclusion(poly, path, r, complete)
    p = result["quadratic_permutation"]
    _check(result["status"] == status and result["endpoint_relation"] == relation and
           p == permutation and (p is None or all(type(i) is int for i in p)),
           "incorrect ownership or permutation claim")


def examples() -> dict:
    return {
        "continuation-square-root-loop": {
            "terms": [[2, 0, 1], [0, 1, -1]], "radius": "1/3",
            "path": [[1, 1], [[0, 1], ["3/4", "3/4"]], [-1, [0, 1]],
                     [[0, -1], ["-3/4", "3/4"]], [1, -1]]},
        "continuation-through-zero": {
            "terms": [[2, 0, 1], [0, 1, -1]], "radius": "1/3",
            "path": [[1, 1], [-1, [0, 1]]], "max_depth": 4},
    }
