"""The two quartic traces forcing v^2-v+1=0 on the residual Gaussian paths."""
import argparse
import json
from fractions import Fraction
from functools import reduce
from itertools import product
from math import prod
from operator import xor
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy

KEY = (16, -1, -1)
X_LIST = sorted(['-1/14', '-1/15', '-1/16', '-1/17', '-1/31', '-15/224',
                 '-15/241', '-16/241', '-16/255', '-2/31', '0'])
# Four form indices, character twist, cubic roots, abscissa of 2 times
# a generator of order four, and trace equation in v,conj(v).
WITNESSES = [
    ((0, 1, 2, 5), 1, [-61455, -119536, -126480], -61455, 'sum'),
    ((1, 3, 4, 5), -1, [856800, 921825, 863744], 921825, 'product'),
]
MINIMAL = (0, 1, 0, -1274978720, -16780587813900)


def replay(field_descent):
    import sys
    sys.path.insert(0, str(field_descent/'fixed-locus'))
    from replay_auxiliary import check_place, prepare
    with TemporaryDirectory() as directory:
        prepare(field_descent, Path(directory))
        from finish import elliptic, field, filter_x, finish, forms, p, quintic, rational_x, scan, v, x
        from independent import check

        state = scan(KEY)
        check(state)
        finish(state)
        original = state['unresolved']
        assert len(state['records']) == 90 and len(original) == 9
        assert state['finite_x'] == X_LIST and not state['missing_twists']
        paths = [state['records'][i]['path'] for i in original]
        basis = [[Fraction(str(p(z).polcoef(i))) for i in range(2)] for z in state['basis']]
        killed, receipt = check_place(KEY, forms(16), basis, paths, 53, 23, True)
        assert len(killed) == 6 and receipt['image_size'] == 13
        remaining = [(*path, 0) for i, path in enumerate(paths) if i not in killed]
        assert len(remaining) == 3
        K = field(-1)
        gens = [p.Mod(p(z), v*v+1) for z in state['basis']]

        def representative(mask):
            return prod((z for j,z in enumerate(gens) if mask >> j & 1), start=p(1))

        for classes in remaining:
            for h in classes:
                assert p.issquare(p.norm(representative(h)))
            for ix, *_ in WITNESSES:
                mask = reduce(xor, (classes[j] for j in ix))
                assert len(p.nfroots(K, x*x-representative(mask))) == 2

        u, w = sympy.symbols('u w')
        for ix, twist, expected_roots, h, equation in WITNESSES:
            _, base_roots, base_scale = elliptic(16, ix, 1)
            roots = [twist*z for z in base_roots]
            assert roots == expected_roots
            j,k,l = roots
            E = p.ellinit([0, -sum(roots), 0, j*k+k*l+l*j, -j*k*l])
            minimal = p.ellchangecurve(E, p.ellglobalred(E)[1])
            assert tuple(map(int,minimal[:5])) == MINIMAL and int(p.ellrank(E)[1]) == 0
            order, invariants, generators = p.elltors(E)
            assert int(order) == 8 and list(map(int,invariants)) == [4,2]
            doubled = p.ellmul(E, generators[0], 2)
            assert list(map(int,doubled)) == [h,0]
            # The rational chord through P and its conjugate gives
            # (x(T)-e)*Norm(x(P)-e) = line(e)^2 at each e != x(T).
            compatible = []
            for m,n in product(range(4), range(2)):
                point = p.elladd(E, p.ellmul(E, generators[0], m),
                                 p.ellmul(E, generators[1], n))
                if len(point) != 1 and all(p.issquare(point[0]-e)
                                           for e in roots if point[0] != e):
                    compatible.append(point)
            assert len(compatible) == 1 and compatible[0] == doubled
            a,b = forms(16)[ix[0]]
            scale = twist*base_scale
            delta = prod(h-z for z in roots if z != h)
            relation = ((scale-h*(a*u+b))*(scale-h*(a*w+b)) -
                        delta*(a*u+b)*(a*w+b))
            expected = u+w-1 if equation == 'sum' else u*w-1
            quotient = sympy.cancel(relation/expected)
            assert quotient.is_Rational and quotient != 0
            print('map', ix, 'twist', twist, 'L', scale, 'double', h,
                  'relation', sympy.factor(relation))

        assert not len(p.nfroots(K, x*x-x+1))
        # The traces were used only for nonrational abscissae. For rational x,
        # a rational value of the original quintic is either a square or the
        # negative of a square if it is a square in Q(i).
        rational_sets = [rational_x(16,t) for t in (-1,1)]
        assert all(xs is not None for xs in rational_sets)
        assert set(filter_x(*KEY, {a for xs in rational_sets for a in xs})) <= set(X_LIST)
        poly = p.Polrev(quintic(16,-1))
        fibres = {a: [str(p.lift(z)) for z in p.nfroots(K, x*x-p.subst(poly,x,p(a)))] for a in X_LIST}
        assert all(fibres.values())
        total = 1+sum(map(len,fibres.values()))
        assert total == 18
        return dict(key=KEY, covering_paths=90, before_split_place=9,
                    after_split_place=3, after_torsion_traces=0,
                    rational_twists=[-1,1], finite_x=X_LIST, ordinates=fibres,
                    projective_points=total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field_descent', type=Path, nargs='?', default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    if not __debug__:
        parser.error('Run with assertions enabled.')
    print(json.dumps(replay(args.field_descent.resolve()), indent=2))


if __name__ == '__main__':
    main()
