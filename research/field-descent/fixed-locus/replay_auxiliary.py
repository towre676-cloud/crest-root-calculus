"""Rebuild the residual paths before applying the new auxiliary-place certificates."""
import argparse
import gzip
import json
import shutil
from functools import reduce
from math import prod
from operator import xor
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

from auxiliary_places import OddPlace, direct_global_controls, good_unit_image, independent_inert_image, independent_split_image, path_code

# For each closure a single sufficient split place; an alternative inert witness for s=18.
WITNESSES = {
    (13,-3,-1): [(61,27)],
    (13,-1,-1): [(73,27)],
    (13,13,-13): [(61,14)],
    (13,3,-3): [(157,72)],
    (15,13,-13): [(211,60)],
    (18,7,2): [(53,22), (17,None)],
}
PRIOR = {(12,-3,-1),(7,-7,-7),(3,2,1),(3,2,-2),(5,2,-2),(7,13,1),
         (3,13,1),(5,13,-13)}


def field_descent_default():
    for parent in Path(__file__).resolve().parents:
        folder = parent / 'research' / 'field-descent'
        if (folder/'quadratic'/'targets.json.gz').is_file():
            return folder
    return None


def prepare(source, work):
    # The upstream rational-list reader uses its own module directory.
    for py in source.glob('*.py'):
        shutil.copyfile(py, work / py.name)
    with gzip.open(source/'census.json.gz', 'rb') as src, (work/'census.json').open('wb') as dst:
        shutil.copyfileobj(src, dst)
    rationals = work/'rational-lists'
    rationals.mkdir()
    with gzip.open(source/'rational-covers.json.gz') as stream:
        for name, row in json.load(stream).items():
            (rationals / (name+'.json')).write_text(json.dumps(row))
    sys.path[:0] = [str(source/'quadratic'), str(work)]


def frontier_places(s, d, c):
    from square_cover import primes, rational_support
    support = set(rational_support(s,c,d))
    for q in sorted(set(primes(1156)) | support):
        if q == 2 or not d % q:
            continue
        roots = [i for i in range(q) if (i*i-d) % q == 0]
        norm = q if roots else q*q
        if q in support:
            if norm <= 149:
                continue
        elif norm > 1156:
            continue
        for root in roots or [None]:
            yield q, root


def check_place(key, forms, basis, paths, q, root, exhaustive):
    s,d,c = key
    place = OddPlace(d,q,root)
    if exhaustive:
        allowed, cells = place.image(forms,c)
    else:
        from square_cover import rational_support
        if q in rational_support(s,c,d):
            allowed, cells = place.image(forms,c)
        else:
            allowed, cells = good_unit_image(forms,c,d,q,root is None)
    if exhaustive and root is not None:
        assert independent_split_image(forms,c,q) == allowed
    elif exhaustive:
        assert independent_inert_image(forms,c,d,q) == allowed
    codes = [place.code(z) for z in basis]
    projections = [path_code(path,codes) for path in paths]
    eliminated = [i for i,row in enumerate(projections) if row not in allowed]
    control_count = direct_global_controls(forms,c,d,place,allowed)
    result = dict(q=q,root=root,cells=cells,image_size=len(allowed),known_special_abscissae=control_count)
    if exhaustive:
        result.update(allowed=sorted(allowed), projected=projections)
    return eliminated, result


def replay(record, frontier):
    from independent import check
    from finish import scan, finish, p, forms, field, v, x
    key = tuple(record['key'])
    assert not record['extra_descent']
    state = json.loads(json.dumps(scan(key)))
    check(state)
    finish(state)
    # Numbering of unresolved paths is basis-dependent in PARI. Only compare counts.
    assert len(state['records']) == record['count']
    assert len(state['unresolved']) == len(record['unresolved'])
    assert state['finite_x'] == record['finite_x'] and state['missing_twists'] == record['missing_twists']
    paths = [state['records'][i]['path'] for i in state['unresolved']]
    # Product of the five ratios differs from the sextic by c times a sixth power.
    # Prove compatibility before using the large-place Hasse-Weil cutoff.
    _,d,c = key
    generators = [p.Mod(p(z),v*v-d) for z in state['basis']]
    for mask in {reduce(xor,path,0) for path in paths}:
        h = c*prod(g for i,g in enumerate(generators) if mask >> i & 1)
        assert len(p.nfroots(field(d),x*x-h)) == 2
    basis = [[Fraction(str(p(z).polcoef(i))) for i in range(2)] for z in state['basis']]
    result = dict(key=key,covering_paths=len(state['records']),initial=len(paths),
                  missing_rational_twists=state['missing_twists'])
    pending = set(range(len(paths)))
    receipts = []
    if key in WITNESSES:
        for q,root in WITNESSES[key]:
            killed, receipt = check_place(key,forms(key[0]),basis,paths,q,root,True)
            assert len(killed) == len(paths) and not state['missing_twists']
            receipts.append(receipt)
        pending.clear()
        result.update(finite_x=state['finite_x'],basis=state['basis'],unresolved_masks=paths)
    elif paths and frontier:
        for q,root in frontier_places(*key):
            killed, receipt = check_place(key,forms(key[0]),basis,paths,q,root,False)
            removed = pending.intersection(killed)
            if removed:
                receipt['removed'] = len(removed)
                receipts.append(receipt)
                pending.difference_update(removed)
    if pending:
        from path_orbits import orbit_sizes
        six,joint = orbit_sizes(key,basis,[paths[i] for i in sorted(pending)])
        result.update(s3_orbit_sizes=six, joint_orbit_sizes=joint)
    result.update(places=receipts,remaining=len(pending))
    print(key, len(paths), '->', len(pending), 'missing twists', state['missing_twists'], flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field-descent', type=Path, default=field_descent_default())
    parser.add_argument('--frontier', action='store_true', help='survey all 21 targets open after the recovered six rank-two families')
    parser.add_argument('--json', type=Path, help='write a machine-readable receipt')
    args = parser.parse_args()
    if not __debug__ or args.field_descent is None:
        parser.error('Run with assertions enabled and provide the repository field-descent directory.')
    source = args.field_descent.resolve()
    with gzip.open(source/'quadratic'/'targets.json.gz') as stream:
        records = json.load(stream)
    selected = [r for r in records if not r['complete'] and tuple(r['key']) not in PRIOR
                and (args.frontier or tuple(r['key']) in WITNESSES)]
    assert len(selected) == (21 if args.frontier else 6)
    with tempfile.TemporaryDirectory() as directory:
        prepare(source, Path(directory))
        results = [replay(record,args.frontier) for record in selected]
    if args.json:
        args.json.write_text(json.dumps(results,indent=2)+'\n')


if __name__ == '__main__':
    main()
