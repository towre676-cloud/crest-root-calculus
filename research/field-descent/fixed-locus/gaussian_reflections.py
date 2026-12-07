#!/usr/bin/env python3
"""Compute exact Gaussian reflection orbits and source-coordinate lower bounds."""
import argparse
import gzip
import json
import sys
import tempfile
from fractions import Fraction
from math import prod
from pathlib import Path

PARAMETERS = {4:Fraction(4), 10:Fraction(1,3), 11:Fraction(7,2)}


def projective_orbit(v):
    return (v,1-v,1/v,1/(1-v),(v-1)/v,v/(v-1))


def run(src, search):
    from finish import field, finish, forms, kernel, p, rational_x, scan, v, x
    from reflection_traces import REFLECTIONS, reflection
    from independent import check
    from source_lists import coeffs, polynomial
    with gzip.open(src/'census.json.gz','rt') as stream:
        census=json.load(stream)
    result=[]
    for s,t in PARAMETERS.items():
        state=json.loads(json.dumps(scan((s,-1,-1))))
        check(state)
        finish(state)
        records=[state['records'][i] for i in state['unresolved']]
        linear=forms(s)
        K=field(-1)
        I=p.Mod(v,v*v+1)
        basis=[p.Mod(p(z),v*v+1) for z in state['basis']]
        reps={mask:prod((g for j,g in enumerate(basis) if mask>>j&1),start=p(1))
              for r in records for mask in [*r['path'],0]}
        ref=[]
        for row in records:
            norms=[kernel(p.norm(reps[m])) for m in [*row['path'],0]]
            labels = {reflection(s,-1,norms,option)[0] for option in row['options']}
            assert len(labels) == 1
            ref.append(labels.pop())
        assert all(ref.count(M)==len(ref)//3 for M in REFLECTIONS.values())
        z=(1+p(str(t))*I)/2
        orbit=projective_orbit(z)
        assert len({str(u) for u in orbit})==6
        seed_w={4:Fraction(845,4),10:Fraction(4225,18),11:Fraction(124579,32)}[s]
        assert -prod(a*z+b for a,b in linear) == p(str(seed_w))**2
        paths={}
        for u in orbit:
            lv=[a*u+b for a,b in linear]
            assert len(p.nfroots(K,x*x+prod(lv)))==2
            hit=[i for i,r in enumerate(records)
                 if all(len(p.nfroots(K,x*x-(lv[j]/lv[-1])/reps[m]))==2
                        for j,m in enumerate(r['path']))]
            assert len(hit)==1 and hit[0] not in paths
            paths[hit[0]]=u
        xs={Fraction(x0) for x0 in state['finite_x']}
        for twist in (-1,1):
            extra=rational_x(s,twist)
            assert extra is not None
            xs.update(Fraction(x0) for x0 in extra)
        new_x=[1/(u-s) for u in orbit]
        assert all(p.lift(y).polcoef(1)!=0 for y in new_x)
        row=dict(shape=s,reflection_parameter=str(t),base_positive_ordinate=str(seed_w),
                 residual_paths=len(records),paths_occupied=len(paths),
                 trace_one_paths=ref.count("sum=1"),
                 normalized_orbit=[list(coeffs(q,2)) for q in orbit],source_rows=[])
        found=[r for r in census if r.get('quadratic_target')==[s,-1,-1]]
        assert len(found)==2
        for r in found:
            assert r['field']==[1,0,1] and r['status']=='open'
            f=polynomial(r['f'],x)
            F=prod(a+(a*s+b)*x for a,b in linear)
            assert f==F or f==-F
            pts=[]
            old=[]
            for xx in [p(str(q)) for q in sorted(xs)]+new_x:
                h=f.subst(x,p.Mod(xx,v*v+1))
                for y in p.nfroots(K,x*x-h):
                    assert y*y==h
                    collection=pts if xx in new_x else old
                    collection.append(dict(x=list(coeffs(xx,2)),y=list(coeffs(y,2))))
            assert len(pts)==12 and len({str(z) for z in old+pts})==len(old)+len(pts)
            row['source_rows'].append(dict(seed=r['seed'],field=r['field'],f=r['f'],
                points_at_infinity=1,certified_lower_bound=1+len(pts)+len(old),
                rational_abscissa_affine_points=old,nonrational_abscissa_affine_points=pts))
        if search:
            poly=(x*x+(2*s-1)**2)*(s*s*x*x+(s-2)**2)*((s-1)**2*x*x+(s+1)**2)
            hits=p.hyperellratpoints(poly,[search,search])
            print('bounded trace-one parametrization',s,search,
                  sorted({str(R[0]) for R in hits}),flush=True)
        result.append(row)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    default=next((d/'research'/'field-descent' for d in Path(__file__).resolve().parents
                  if (d/'research'/'field-descent'/'fixed-locus'/'replay_auxiliary.py').exists()),None)
    parser.add_argument('--field-descent',type=Path,default=default)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--search',type=int,default=0,help='Optional bounded search of the full reflection sextic.')
    args=parser.parse_args()
    if not __debug__ or args.field_descent is None:
        parser.error('Use assertions and supply --field-descent research/field-descent.')
    src=args.field_descent.resolve()
    sys.path.insert(0,str(src/'fixed-locus'))
    from replay_auxiliary import prepare
    with tempfile.TemporaryDirectory() as tmp:
        prepare(src,Path(tmp))
        data=run(src,args.search)
    result=json.dumps(data,indent=2)+'\n'
    if args.json:
        args.json.write_text(result)
    print(result,end='')
