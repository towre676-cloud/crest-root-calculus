#!/usr/bin/env python3
"""Rebuild the residual covers and test both order-three residue discs at 19 and 31."""
import argparse
import json
import sys
import tempfile
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import isqrt, prod
from operator import xor
from pathlib import Path
from types import SimpleNamespace

PRIMES = (19, 31)
QUADRATIC = {(3,13,-13): (3,3), (5,13,1): (3,3),
             (4,-1,-1): (0,0), (10,-1,-1): (0,0),
             (11,-1,-1): (0,0), (16,-1,-1): (3,3)}
RATIONAL = {(3,-13): (0,0), (5,13): (0,0), (6,-13): (6,0),
            (8,-13): (0,6), (10,-13): (0,0), (17,-13): (0,0)}


def centres(q):
    roots = [u for u in range(q) if (u*u-u+1) % q == 0]
    assert len(roots) == 2
    return roots


def permits_trace(s, d, record, norms, u, q):
    from finish import elliptic, involutions, kernel

    # The involutions act on quintic x=1/(v-s), whose coordinates are [1:u-s].
    h = u-s
    for indices, scale, flag in record['options']:
        indices = tuple(indices)
        ops = involutions(s, d, indices, scale, flag)
        if not ops:
            continue
        _, roots, _ = elliptic(s, indices, scale)
        target = [kernel(norms[indices[0]]*norms[j]) for j in indices[1:]]
        twist = 1 if flag == 1 else d
        allowed = []
        for t, mat in zip(roots, ops):
            signed = [kernel(twist*(t-z)) if z != t
                      else kernel(prod(t-w for w in roots if w != t)) for z in roots]
            if signed == target:
                allowed.append(mat)
        if not any(((a+b*h)*h-c-e*h) % q == 0 for a,b,c,e in allowed):
            return False
    return True


def quadratic_tests():
    from auxiliary_places import OddPlace, path_code
    from finish import finish, forms, kernel, p, scan, v
    from independent import check
    from replay_auxiliary import check_place

    out = []
    for key, expected in QUADRATIC.items():
        s,d,c = key
        state = json.loads(json.dumps(scan(key)))
        check(state)
        finish(state)
        linear = forms(s)
        records = [state['records'][i] for i in state['unresolved']]
        basis = [[Fraction(str(p(z).polcoef(j))) for j in range(2)] for z in state['basis']]
        if key == (16,-1,-1):
            killed,_ = check_place(key, linear, basis, [r['path'] for r in records], 53, 23, False)
            assert (len(records), len(killed)) == (9,6)
            records = [r for i,r in enumerate(records) if i not in killed]
        assert len(records) == {3:3,5:3,4:6,10:6,11:12,16:3}[s]
        generators = [p.Mod(p(z),v*v-d) for z in state['basis']]
        norms = [kernel(p.norm(g)) for g in generators]
        def norm_class(mask):
            return kernel(prod(n for j,n in enumerate(norms) if mask >> j & 1))
        for q,want in zip(PRIMES,expected):
            place = OddPlace(d,q,None)
            codes = [place.code(z) for z in basis]
            compatible = [r for r in records if not any(path_code(r['path'],codes))]
            per_disc = []
            for u in centres(q):
                assert all((a*u+b) % q for a,b in linear)
                survivors = sum(permits_trace(s,d,r,[norm_class(m) for m in [*r['path'],0]],u,q)
                                for r in compatible)
                assert survivors == want
                per_disc.append([u,len(compatible),survivors])
            good = all((a*e-b*h) % q for (a,b),(h,e) in combinations(linear,2))
            out.append(dict(key=list(key),p=q,residual_paths=len(records),
                            distinct_branches=good,disc_unit_trace_counts=per_disc))
    return out


def rational_tests():
    from auxiliary_places import OddPlace, independent_split_image, path_code, valuation
    from finish import forms
    from height_driver import RationalCover
    from rank_screen import prime_factors

    out = []
    for (s,tw), expected in RATIONAL.items():
        linear = forms(s)
        dets = [a*t-b*h for (a,b),(h,t) in combinations(linear,2)]
        bad = sorted({2,*prime_factors(tw),*(q for n in dets for q in prime_factors(n))})
        cover = RationalCover(SimpleNamespace(forms=linear,bad=bad))
        rows,_ = cover.cover(tw)
        paths = [r['path'][:-1] for r in rows if not r['witness']]
        assert len(paths) == 6
        # Good primes outside the original rational cover screen through its geometric ceiling.
        for q in range(49,1157,2):
            if q in bad or any(q % n == 0 for n in range(2,isqrt(q)+1)):
                continue
            place = OddPlace(1,q,1)
            codes = [place.code((g,0)) for g in cover.basis]
            allowed = independent_split_image(linear,tw,q)
            assert all(path_code(path,codes) in allowed for path in paths)
        for q,want in zip(PRIMES,expected):
            place = OddPlace(1,q,1)
            codes = [place.code((g,0)) for g in cover.basis]
            depth = 1+max(valuation(n,q) for n in dets)
            modulus = q**depth
            per_disc = []
            for u in centres(q):
                images = set()
                for v in range(u,modulus,q):
                    values = [(a*v+b) % modulus for a,b in linear]
                    local = [place.integer_code(n,0) if n else None for n in values]
                    assert local.count(None) <= 1
                    discrepancy = reduce(xor,(z for z in local if z is not None),place.integer_code(tw,0))
                    if None in local:
                        local[local.index(None)] = discrepancy
                    elif discrepancy:
                        continue
                    images.add(tuple(z ^ local[-1] for z in local[:-1]))
                compatible = sum(path_code(path,codes) in images for path in paths)
                assert compatible == want
                branches = sorted(str(Fraction(-b,a)) for a,b in linear if (a*u+b) % q == 0)
                per_disc.append([u,len(images),compatible,branches])
            out.append(dict(shape=s,twist=tw,p=q,depth=depth,residual_paths=len(paths),
                            disc_image_path_branch_counts=per_disc))
    return out


def known_disc_points(src):
    import gzip
    from finish import forms, kernel, rational_x
    with gzip.open(src/'quadratic'/'targets.json.gz','rt') as stream:
        base = {tuple(r['key']):r['finite_x'] for r in json.load(stream)}
    result = []
    for key in sorted(set(QUADRATIC) | {(s,13,-13) for s in (6,8,10,17)}):
        s,d,c = key
        xs = set(base[key])
        for t in (c,kernel(c*d)):
            extra = rational_x(s,t)
            if extra is not None:
                xs.update(extra)
        # All already resolved finite abscissae for these targets are rational.
        xs = {Fraction(x) for x in xs}
        vs = {Fraction(s)} | {s+1/x for x in xs if x}
        for q in PRIMES:
            for u in centres(q):
                hits = sorted(str(v) for v in vs if (v.numerator-u*v.denominator)%q == 0)
                assert all(any(a*Fraction(v)+b == 0 for a,b in forms(s)) for v in hits)
                assert len(hits) == (3 if (s,q) in ((6,31),(8,19)) else 0)
                if hits:
                    result.append(dict(key=list(key),prime=q,centre=u,known_v=hits))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = next((d/'research'/'field-descent' for d in Path(__file__).resolve().parents
                    if (d/'research'/'field-descent'/'fixed-locus'/'replay_auxiliary.py').exists()),None)
    parser.add_argument('--field-descent', type=Path, default=default)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    if not __debug__ or args.field_descent is None:
        parser.error('Use assertions and supply --field-descent research/field-descent.')
    src = args.field_descent.resolve()
    sys.path.insert(0,str(src/'fixed-locus'))
    from replay_auxiliary import prepare
    with tempfile.TemporaryDirectory() as tmp:
        prepare(src,Path(tmp))
        quadratic = quadratic_tests()
        arc = src.parent/'recovered'/'2026-12-07'/'inert17-invariant-prime113-two-closures'
        sys.path.insert(0,str(arc))
        result = dict(quadratic=quadratic,rational=rational_tests(),known_disc_points=known_disc_points(src))
    encoded = json.dumps(result,indent=2)+'\n'
    if args.json:
        args.json.write_text(encoded)
    print(encoded,end='')


if __name__ == '__main__':
    main()
