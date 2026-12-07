#!/usr/bin/env python3
"""Four auxiliary primes exclude the unoccupied Gaussian shape-11 orbit."""
import argparse
import json
import sys
import tempfile
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import prod
from operator import xor
from pathlib import Path

# Each projection has X=k*t^2. The roots of the cubic and one odd-index witness follow.
MODELS = [(121,(-53361,-81,0),(-51975,1933470)),
          (111925,(-161172,-74925,0),(-152100,10319400))]
PRIMES = (13,17,19,41)


def model_points(p, roots, G):
    a2,a4,a6=-sum(roots),sum(a*b for a,b in combinations(roots,2)),-prod(roots)
    coeff=[0,a2,0,a4,a6]
    E=p.ellinit(coeff)
    assert int(p.ellrank(E)[1])==1 and p.ellisoncurve(E,G)
    order, orders, gens=p.elltors(E)
    tors=[[0]]
    for n,H in zip(orders,gens):
        tors=[p.elladd(E,T,p.ellmul(E,H,m)) for T in tors for m in range(int(n))]
    assert len(tors)==int(order)
    for T in tors:
        W=p.elladd(E,G,T)
        assert len(W)==2 and W[0] not in roots
        assert any(not p.issquare(W[0]-z) for z in roots)
    # Thus G modulo torsion is not a double, and spans the free part modulo four.
    return coeff,tors


def residue_x_classes(p, coeff, G, tors, q):
    Eq=p.ellinit(coeff,q)
    assert int(p.lift(Eq.disc()))%q
    def key(W):
        return tuple(int(p.lift(z)) for z in W) if len(W)==2 else (0,)
    allpoints=[(0,)]+[(u,w) for u,w in product(range(q),repeat=2)
                       if (w*w-u**3-coeff[1]*u*u-coeff[3]*u-coeff[4])%q==0]
    assert len(allpoints)==int(p.ellcard(Eq))
    four={key(p.ellmul(Eq,W,4)) for W in allpoints}
    result={}
    for m in range(4):
        for j,T in enumerate(tors):
            W=p.elladd(Eq,p.ellmul(Eq,G,m),p.ellmul(Eq,T,1))
            for R in four:
                V=key(p.elladd(Eq,W,R))
                xx=V[0] if len(V)==2 else None
                result.setdefault(xx,set()).add((m,j))
    return result


def run(src):
    from auxiliary_places import OddPlace, path_code
    from finish import field, finish, forms, kernel, p, scan, v, x
    from reflection_traces import reflection
    from independent import check
    from path_orbits import orbit_sizes

    state=json.loads(json.dumps(scan((11,-1,-1))))
    check(state)
    finish(state)
    basis=[p.Mod(p(z),v*v+1) for z in state['basis']]
    pairs=[[Fraction(str(p.lift(g).polcoef(j))) for j in range(2)] for g in basis]
    records=[state['records'][i] for i in state['unresolved']]
    linear=forms(11)
    reps={m:prod((g for j,g in enumerate(basis) if m>>j&1),start=p(1))
          for row in records for m in [*row['path'],0]}
    traceone=[]
    for row in records:
        norms=[kernel(p.norm(reps[m])) for m in [*row['path'],0]]
        labels = {reflection(11,-1,norms,option)[0] for option in row['options']}
        assert len(labels) == 1
        if labels == {'sum=1'}:
            assert norms==[1,1,1,37,37,1]
            traceone.append(row['path'])
    assert len(traceone)==4 and len(records)==12
    fixed=[]
    for k,rr,G in MODELS:
        coeff,tors=model_points(p,rr,G)
        sq=x*x
        A,B,C=(sq+441)/37,(121*sq+81)/37,100*sq+144
        expected=(sq*A*B if k==121 else sq*B*C)
        factor=prod(k*sq-r for r in rr)/expected
        assert factor.poldegree()==0 and p.issquare(factor)
        fixed.append((coeff,G,tors))
    assert [len(t) for _,_,t in fixed]==[8,4]
    classes=[set(product(range(4),range(len(tors)))) for _,_,tors in fixed]
    states=[set(product(*classes)) for _ in traceone]
    expected_counts = ([32]*4, [8]*4, [4]*4, [0,0,4,4])
    for q, expected in zip(PRIMES, expected_counts):
        assert all((a*d-b*c)%q for (a,b),(c,d) in combinations(linear,2))
        tables=[residue_x_classes(p,coef,G,tors,q) for coef,G,tors in fixed]
        roots=[j for j in range(q) if (j*j+1)%q==0]
        places=[OddPlace(-1,q,a) for a in (roots or [None])]
        projected=[tuple(path_code(path,[pl.code(pair) for pair in pairs]) for pl in places)
                   for path in traceone]
        cache=[set() for _ in traceone]
        squares={j*j%q for j in range(q)}
        for j in [*range(q),None]:
            A,B=(j,1) if j is not None else (1,0)
            a,b,c= A*A+441*B*B,121*A*A+81*B*B,100*A*A+144*B*B
            if any(n%q not in squares for n in (37*a,37*b,c)):
                continue
            codes=[]
            for pl in places:
                values=[]
                for h,l in linear:
                    re,im=(h+2*l)*B,h*A
                    zero=(re*re+im*im)%q==0 if pl.root is None else (re+pl.root*im)%q==0
                    values.append(None if zero else pl.integer_code(re,im))
                assert values.count(None)<=1
                discrepancy=reduce(xor,(u for u in values if u is not None),pl.integer_code(-1,0))
                if None in values:
                    values[values.index(None)]=discrepancy
                elif discrepancy:
                    break
                codes.append(tuple(u^values[-1] for u in values[:-1]))
            if len(codes)!=len(places):
                continue
            found=[table.get(k*j*j%q if j is not None else None,set())
                   for (k,_,_),table in zip(MODELS,tables)]
            for i,candidate in enumerate(projected):
                if tuple(codes)==candidate:
                    cache[i].update(product(*found))
        states=[a&b for a,b in zip(states,cache)]
        assert sorted(map(len,states)) == expected
        print(q,expected)
    assert sorted(map(len,states))==[0,0,4,4]
    # Generate the signed S3 action independently of path numbering. Over Q(i), -1 is square.
    def orbit(path):
        out=set()
        for _ in range(3):
            a,b,c,d,e,f=path
            refl=(b,a,f,e,d,c)
            out.update((path,tuple(j^refl[-1] for j in refl)))
            perm=(f,d,b,c,a,e)
            path=tuple(j^perm[-1] for j in perm)
        return out
    excluded=set().union(*(orbit(tuple(h)+(0,)) for h,st in zip(traceone,states) if not st))
    assert len(excluded)==6
    # The existing independent action verifier checks the form substitutions and Galois action.
    assert orbit_sizes((11,-1,-1),pairs,[list(z[:-1]) for z in excluded])==([6],[6])
    allpaths={tuple(row['path'])+(0,) for row in records}
    assert excluded<=allpaths
    K=field(-1)
    I=p.Mod(v,v*v+1)
    known=(p(1)+7*I/2)/2
    from gaussian_reflections import projective_orbit
    occupied=set()
    for u in projective_orbit(known):
        forms_at_u=[a*u+b for a,b in linear]
        for row in records:
            if all(len(p.nfroots(K,x*x-forms_at_u[j]/forms_at_u[-1]/reps[m]))==2
                   for j,m in enumerate(row['path'])):
                occupied.add(tuple(row['path'])+(0,))
    assert allpaths-excluded==occupied
    print('Six paths excluded; six paths occupied by the exhibited point orbit.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    default=next((d/'research'/'field-descent' for d in Path(__file__).resolve().parents
                  if (d/'research'/'field-descent'/'fixed-locus'/'replay_auxiliary.py').exists()),None)
    parser.add_argument('--field-descent',type=Path,default=default)
    args=parser.parse_args()
    if not __debug__ or args.field_descent is None:
        parser.error('Use assertions and supply --field-descent research/field-descent.')
    src=args.field_descent.resolve()
    sys.path.insert(0,str(src/'fixed-locus'))
    from replay_auxiliary import prepare
    with tempfile.TemporaryDirectory() as tmp:
        prepare(src,Path(tmp))
        run(src)
