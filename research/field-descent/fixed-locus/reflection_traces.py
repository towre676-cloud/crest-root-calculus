"""Certify three global reflection equations on five unfinished quadratic targets."""
import argparse
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import product
from math import gcd, prod
from operator import xor
from pathlib import Path
from tempfile import TemporaryDirectory


# Number of original covering paths, paths left for each of three reflections,
# and still missing rational scales. No prime-dependent filter is needed.
TARGETS = {
    (3, 13, -13): (15, 1, [-13]),
    (5, 13, 1): (15, 1, [13]),
    (4, -1, -1): (24, 2, []),
    (10, -1, -1): (189, 2, []),
    (11, -1, -1): (60, 4, []),
}


def primitive(coefficients):
    common = gcd(*coefficients)
    assert common
    if next(c for c in coefficients if c) < 0:
        common = -common
    return tuple(c//common for c in coefficients)


# Coefficients of v*w, v+w, 1 for w=conj(v).
REFLECTIONS = {
    (0, 1, -1): 'sum=1',
    (1, 0, -1): 'product=1',
    (1, -1, 0): 'product=sum',
}


@lru_cache(None)
def quartic_data(shape, indices, scale, twist):
    from scan import elliptic, forms, p
    _, roots, base_scale = elliptic(shape, indices, scale)
    roots = [twist*z for z in roots]
    j,k,l = roots
    curve = p.ellinit([0, -sum(roots), 0, j*k+k*l+l*j, -j*k*l])
    assert int(p.ellrank(curve)[1]) == 0
    order, periods, gens = p.elltors(curve)
    torsion = []
    for coeffs in product(*(range(int(n)) for n in periods)):
        point = p([0])
        for n, generator in zip(coeffs, gens):
            point = p.elladd(curve, point, p.ellmul(curve, generator, n))
        if len(point) > 1:
            torsion.append(tuple(Fraction(str(z)) for z in point))
    assert len(set(torsion)) + 1 == int(order) == prod(map(int,periods))
    return roots, twist*base_scale, forms(shape)[indices[0]], torsion


def reflection(shape, d, norm_classes, option):
    from scan import kernel
    indices, scale, flag = option
    assert flag in (1,2)
    roots, scale_x, (a,b), torsion = quartic_data(
        shape, tuple(indices), scale, 1 if flag == 1 else d)
    # x(P)-root_j is a rational constant times ell_j/ell_0.
    # At root_j != x(T) the rational chord gives
    # Norm(x(P)-root_j)*(x(T)-root_j) = line(root_j)^2.
    norms = [kernel(norm_classes[indices[0]]*norm_classes[i]) for i in indices[1:]]
    allowed = [(h,k) for h,k in torsion
               if all(h == e or kernel(h-e) == n for e,n in zip(roots,norms))]
    assert len(allowed) == 1
    h, k = allowed[0]
    assert k == 0 and h.denominator == 1
    h = h.numerator
    delta = prod(h-e for e in roots if e != h)
    # (x(P)-h)*(x(conj(P))-h)=delta, after clearing both denominators.
    coeffs = (a*a*(h*h-delta), a*b*(h*h-delta)-a*h*scale_x,
              (scale_x-h*b)**2-delta*b*b)
    return REFLECTIONS[primitive(coeffs)], len(torsion)+1


def certify(key, counts):
    from independent import check
    from finish import field, finish, kernel, p, scan, v, x
    s,d,c = key
    record = scan(key)
    check(record)
    finish(record)
    n, per_reflection, missing = counts
    assert len(record['records']) == n and len(record['unresolved']) == 3*per_reflection
    assert record['missing_twists'] == missing
    # The earlier completely treated paths yield only rational abscissae.
    assert all(p(q).type() in ('t_INT','t_FRAC') for q in record['finite_x'])
    K = field(d)
    gens = [p.Mod(p(z),v*v-d) for z in record['basis']]
    norms = [kernel(p.norm(z)) for z in gens]

    @lru_cache(None)
    def product_class(mask):
        return prod((z for i,z in enumerate(gens) if (mask>>i)&1),start=p(1))

    distribution = Counter()
    group_orders = set()
    for i in record['unresolved']:
        residual = record['records'][i]
        masks = (*residual['path'], 0)
        norm_classes = [kernel(prod(z for j,z in enumerate(norms) if (m>>j)&1)) for m in masks]
        checked = set()
        for option in residual['options']:
            ix, scale, flag = option
            m = reduce(xor, (masks[j] for j in ix))
            assert len(p.nfroots(K,x*x-product_class(m)/scale)) == 2
            name, order = reflection(s,d,norm_classes,option)
            checked.add(name)
            group_orders.add(order)
        assert len(checked) == 1
        name = checked.pop()
        if key == (5,13,1) and name == 'sum=1':
            for mask, scalar in zip(masks,(5,5,1,5,5,1)):
                assert len(p.nfroots(K, x*x-product_class(mask)/scalar)) == 2
        distribution[name] += 1
    assert distribution == Counter({name: per_reflection for name in REFLECTIONS.values()})
    return dict(key=key, original_paths=n, residual_paths=sum(distribution.values()),
                reflection_counts=dict(sorted(distribution.items())),
                torsion_group_orders=sorted(group_orders), missing_rational_twists=missing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field_descent', type=Path, nargs='?', default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    if not __debug__:
        parser.error('Run with assertions enabled.')
    source = args.field_descent.resolve()
    sys.path.insert(0, str(source/'fixed-locus'))
    from replay_auxiliary import prepare
    with TemporaryDirectory() as tmp:
        prepare(source, Path(tmp))
        result = [certify(key, counts) for key,counts in TARGETS.items()]
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
