"""Crest–Root cubic fibres over the biquadratic branch field."""

from math import gcd, isqrt

import sympy as sp

from .projector import _check, _coeff, _poly, _same

_SIGNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
_TAGS = ("++", "+-", "-+", "--")
_ONE = _poly([1])
_ZERO = _poly([0])
_N = _poly([1, 0, -9, 0])
_D = _poly([1, 0, -1])


def _permutation(s, t):
    return [_TAGS[_SIGNS.index((s*i, t*j))] for i, j in _SIGNS]


def _compose(left, right):
    """Primitive integral representative in PGL(2,Q)."""
    a, b, c, d = left
    e, f, g, h = right
    m = (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)
    scale = gcd(*m)
    if next(x for x in m if x) < 0:
        scale = -scale
    return tuple(x // scale for x in m)


def _deck():
    """Certify the full rational function identities before specialization."""
    identity = (1, 0, 0, 1)
    rotation = (3, 3, -1, 3)
    reflection = (1, 0, 0, -1)
    m = identity
    actions = []
    seen = set()
    for j in range(6):
        for h in (0, 1):
            g = _compose(reflection, m) if h else m
            a, b, c, d = g
            _check(a*d != b*c and g not in seen, "invalid deck element")
            seen.add(g)
            num, den = _poly([a, b] if a else [b]), _poly([c, d] if c else [d])
            n = num**3 - 9*num*den**2
            q = (num**2 - den**2)*den
            s, t = (-1)**(j+h), (-1)**h
            for sign, weight in ((s, 27), (t, -27)):
                _check((n**2 + weight*q**2)*_N*_D ==
                       sign*(_N**2 + weight*_D**2)*n*q, "deck identity failed")
            actions.append({"power": j, "reflection": h, "matrix": list(g),
                            "permutation": _permutation(s, t)})
        m = _compose(rotation, m)
    _check(m == identity and _compose(reflection, reflection) == identity and
           _compose(_compose(_compose(reflection, rotation), reflection), rotation)
           == identity, "dihedral relations failed")
    return actions


def _add(a, b):
    return tuple(v + w for v, w in zip(a, b))


def _encode(v):
    return [_coeff(c) for c in v]


def _read_elements(result):
    _check(type(result) is dict and type(result.get("fibres")) is list
           and len(result["fibres"]) == 4, "expected four fibres")
    for row in result["fibres"]:
        _check(type(row) is dict and type(row.get("projector")) is list
               and len(row["projector"]) == 4, "expected four field coordinates")
        e = tuple(_poly(c) for c in row["projector"])
        _check(all(c.degree() < 12 for c in e), "unreduced branch projector")
        yield e


def _compute(request, supplied=None):
    _check(type(request) is dict and list(request) == ["U"]
           and type(next(iter(request))) is str, "expected U alone")
    u = request["U"]
    _check(type(u) is int and -54 < u < 54 and isqrt(u+54)**2 != u+54,
           "need integer -54 < U < 54 with nonsquare U+54")
    aa, bb = u+54, u-54
    factors = (1, aa, bb, aa*bb)
    p = _N**4 - u*_N**2*_D**2 + 729*_D**4
    _check(p.degree() == 12 and p.gcd(p.diff()).is_one and p.gcd(_N*_D).is_one,
           "singular or polar specialization")

    def multiply(v, w, reduce=True):
        # Field basis indices are the exponents of a and b as two bits.
        z = [_ZERO] * 4
        for i, vi in enumerate(v):
            if vi.is_zero:
                continue
            for j, wj in enumerate(w):
                if not wj.is_zero:
                    z[i ^ j] += (vi*wj).mul_ground(factors[i & j])
        return tuple(c.rem(p) for c in z) if reduce else tuple(z)

    zero = (_ZERO,)*4
    one = (_ONE, _ZERO, _ZERO, _ZERO)
    if supplied is None:
        r = (_N * _D.invert(p)).rem(p)
        ri = (27 * r.invert(p)).rem(p)
        a_part = (r + ri).mul_ground(sp.Rational(1, aa))
        b_part = (r - ri).mul_ground(sp.Rational(1, bb))
        mixed = (a_part * b_part).rem(p)
        elements = [tuple(c.mul_ground(sp.Rational(scale, 4)) for c, scale in
                          zip((_ONE, a_part, b_part, mixed), (1, s, t, s*t)))
                    for s, t in _SIGNS]
    else:
        elements = list(_read_elements(supplied))

    total, product = zero, one
    fibres = []
    for i, ((s, t), e) in enumerate(zip(_SIGNS, elements)):
        f = (_N, _D.mul_ground(sp.Rational(-s, 2)),
             _D.mul_ground(sp.Rational(-t, 2)), _ZERO)
        product = multiply(product, f, reduce=False)
        _check(multiply(e, f) == zero, "projector assigned to wrong cubic")
        _check(multiply(e, e) == e, "nonidempotent")
        for other in elements[:i]:
            _check(multiply(e, other) == zero, "nonorthogonal projectors")
        total = _add(total, e)
        for a_sign, b_sign in ((-1, 1), (1, -1)):
            conjugate = (e[0], a_sign*e[1], b_sign*e[2], a_sign*b_sign*e[3])
            _check(conjugate == elements[_SIGNS.index((s*a_sign, t*b_sign))],
                   "conjugate branch mismatch")
        # Independent trace of multiplication in the power basis over K.
        tr = [sp.S.Zero]*4
        for j in range(12):
            for k, v in enumerate(e):
                tr[k] += (v * _poly([1] + [0]*j)).rem(p).nth(j)
        _check(tr == [3, 0, 0, 0], "incorrect branch rank")
        fibres.append({"label": _TAGS[i], "cubic": _encode(f),
                       "projector": _encode(e), "rank": int(tr[0])})
    _check(product == (p, _ZERO, _ZERO, _ZERO), "cubic product differs from P")
    _check(total == one, "incomplete resolution")
    return {"status": "certified", "U": u, "P": _coeff(p),
            "field": {"basis": ["1", "a", "b", "ab"], "a2": aa, "b2": bb},
            "fibres": fibres, "resolution": _encode(total), "deck": _deck(),
            "conjugation": {"flip_a": _permutation(-1, 1), "flip_b": _permutation(1, -1)}}


def build(request: dict) -> dict:
    return _compute(request)


def verify(request: dict, result: dict) -> None:
    """Verify the supplied decomposition by ring identities without rebuilding its formula."""
    _check(type(result) is dict, "expected a Crest result")
    _check(_same(result, _compute(request, result)), "Crest certificate mismatch")


def examples() -> dict:
    return {f"crest-{u}": {"U": u} for u in (1, 2, 3, 5, 7)}
