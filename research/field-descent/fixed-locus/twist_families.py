"""Classify the rational four-form quotients on the current missing rational twists.

Run inside research/field-descent/fixed-locus, or pass --research /path/to/research.
Uses PARI via cypari2 for arithmetic, python-flint for rigorous real balls, and
the archived RationalCover for the rational squareclass enumeration.
"""
import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import gcd, isqrt, prod
from operator import xor
from pathlib import Path
from types import SimpleNamespace

from cypari2 import Pari
from flint import arb, ctx


# Nonbranch witnesses for the six open rational covering problems, in v=A/B.
WITNESSES = {(3,-13): (19,53), (5,13): (5,29), (6,-13): (2,5),
             (8,-13): (4,11), (10,-13): (5,11), (17,-13): (8,19)}
CONTROL = (14,39)


def canonical(roots, sf):
    """Quartic quotient -> short split cubic with roots d*(0,U,V)."""
    a,b,c = sorted(roots)
    r,t = b-a,c-b
    g = gcd(r,t)
    assert r != t     # no symmetric progression in this inventory
    sign = 1 if r<t else -1
    u,v = min(r,t)//g,(r+t)//g
    d = sign * sf(g)
    h = g//abs(d)
    assert isqrt(h)**2 == h
    origin = a if sign==1 else c
    assert {e-origin for e in roots} == {0,h*d*u,h*d*v}
    return (u,v,d)


def rational_paths(s,c,setup):
    RationalCover, prime_factors, sf = setup
    forms = [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,1-s)]
    bad = sorted({2,*prime_factors(c),
                  *(p for (a,b),(u,t) in combinations(forms,2)
                    for p in prime_factors(a*t-b*u))})
    cover = RationalCover(SimpleNamespace(forms=forms, bad=bad))
    rows,_ = cover.cover(c)
    paths = {tuple(row['path']) for row in rows if not row['witness']}
    assert len(paths)==6
    if (s,c) in WITNESSES:
        v = Fraction(*WITNESSES[s,c])
        orbit = {v,1-v,1/v,1/(1-v),v/(v-1),(v-1)/v}
        supported = set()
        for z in orbit:
            values=[a*z.numerator+b*z.denominator for a,b in forms]
            sq=c*prod(values)
            assert sq>0 and isqrt(sq)**2==sq
            supported.add(tuple(cover.EL.index(sf(a*values[-1])) for a in values))
        assert supported==paths
        prime = {6:19,8:31}.get(s)
        if prime:
            residues=Counter(z.numerator*pow(z.denominator,-1,prime)%prime for z in orbit)
            fixed={r for r in range(prime) if (r*r-r+1)%prime==0}
            assert residues=={r:3 for r in fixed}
            assert all((a*t-b*u)%prime for (a,b),(u,t) in combinations(forms,2))
            print("rational control",s,"prime",prime,"fixed-disc counts",dict(sorted(residues.items())))
    return forms,cover,sorted(paths)


def quotients(s,c,setup):
    _, _, sf = setup
    forms,cover,paths = rational_paths(s,c,setup)
    inventory=set()
    control_models={}
    for path in paths:
        control_models[path]=[]
        for ix in combinations(range(6),4):
            h=cover.EL[reduce(xor,(path[i] for i in ix))]
            a,b=forms[ix[-1]]
            pairs=[(u,a*t-b*u) for u,t in [forms[i] for i in ix[:-1]]]
            L=a*h*prod(delta for _,delta in pairs)
            assert all(L*u%delta==0 for u,delta in pairs)
            roots=[-L*u//delta for u,delta in pairs]
            if ix==(0,1,2,4):
                roots0=[r-roots[1] for r in roots]
                assert roots0==[h*(s-1)**2*(2*s-1)**2,0,
                                h*(s-1)**2*(s*s-s+1)**2]
            model=canonical(roots,sf)
            inventory.add(model)
            if model[:2]==(81,3721):
                control_models[path].append((ix,model[2]))
    return inventory,control_models


def elliptic(pari,u,v,d):
    a,b=u*d,v*d
    return pari.ellinit([0,-a-b,0,a*b,0])


def coefficients(pari,base,curve,d,prime_factors):
    """Unramified quadratic twisting and individually determined ramified factors."""
    D=d if d%4==1 else 4*d
    M=len(base)-1
    # Periodicity avoids millions of redundant character evaluations.
    residues={a:int(pari.kronecker(D,a)) for a in range(min(abs(D),M+1))}
    twisted=[0]+[residues[n%abs(D)]*base[n] for n in range(1,M+1)]
    conductor=int(pari.ellglobalred(curve)[0])
    for p in prime_factors(D):
        at_p=int(pari.ellap(curve,p))
        good=conductor%p!=0
        old,current=1,at_p
        power=p
        while power<=M:
            for m in range(1,M//power+1):
                if m%p:
                    twisted[power*m]=current*twisted[m]
            old,current=current,at_p*current-(p*old if good else 0)
            power*=p
    return twisted


def central_value(pari,curve,coefficients,lower,upper):
    assert int(pari.ellrootno(curve))==1
    N=int(pari.ellglobalred(curve)[0])
    ctx.prec=96
    q=(-2*arb.pi()/arb(N).sqrt()).exp()
    partial=arb(0)
    M=len(coefficients)-1
    for n in range(M,0,-1):
        partial=partial*q+arb(coefficients[n])/n
    partial*=2*q
    tail=4*q**(M+1)/(1-q)
    assert partial-tail>arb(lower) and partial+tail<arb(upper)
    print(f"N={N}, M={M}, partial={partial}, tail<={tail}, L in ({lower},{upper})")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', type=Path, default=Path(__file__).resolve().parents[2])
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    root=args.research.resolve()
    sys.path.insert(0,str(root/'recovered/2026-12-07/inert17-invariant-prime113-two-closures'))
    from height_driver import RationalCover
    from rank_screen import prime_factors,sf
    fd=root/'field-descent'
    frontier=json.loads((fd/'fixed-locus/source_lists.json').read_text())
    with gzip.open(fd/'quadratic/targets.json.gz') as stream:
        records={tuple(row['key']):row for row in json.load(stream)}
    pending={(s,c) for s,d,t in frontier['remaining_two_character_targets']
             for c in records[s,d,t]['missing_twists']}
    assert pending==set(WITNESSES)
    pari=Pari()
    pari.allocatemem(128_000_000,512_000_000,silent=True)
    inventories={}
    for key in sorted(pending|{CONTROL}):
        models,by_path=quotients(*key,(RationalCover,prime_factors,sf))
        inventories[key]=models
        if key==CONTROL:
            for path,pairs in by_path.items():
                assert sorted(d for _,d in pairs)==[-910,915,33306]
            path=(0,83,64,104,95,0)
            print("seed-2 representative",by_path[path])
        print(key, 'open four-form search paths',len(by_path),'distinct models',len(models))
    assert inventories[3,-13]==inventories[5,13]
    assert len(inventories[CONTROL])==15
    assert all(len(inventories[k])==(14 if k[0] in (3,5) else 15) for k in pending)
    active=set.union(*(inventories[k] for k in pending))
    groups=defaultdict(set)
    for u,v,d in active:
        groups[u,v].add(d)
    assert len(active)==74 and len(groups)==20 and (81,3721) not in groups
    assert len(set.union(*inventories.values()))==89
    print("open inventory: 36 paths, 540 quotient occurrences, 74 rational models, 20 families")
    ranks=Counter()
    allmodels=active | inventories[CONTROL]
    for u,v in sorted({(a,b) for a,b,d in allmodels}):
        seed=(u,v)==(81,3721)
        base=[0]+[int(a) for a in pari.ellan(elliptic(pari,u,v,1),850000 if seed else 1024)]
        for d in sorted(d for a,b,d in allmodels if (a,b)==(u,v)):
            curve=elliptic(pari,u,v,d)
            M=850000 if seed and d in (915,33306) else 1024
            co=coefficients(pari,base[:M+1],curve,d,prime_factors)
            assert co[1:1025]==list(map(int,pari.ellan(curve,1024)))
            if (u,v,d) in active or seed and d==-910:
                lo,hi=map(int,pari.ellrank(curve)[:2])
                assert 0<lo==hi
                if (u,v,d) in active:
                    ranks[lo]+=1
                else:
                    assert lo==2
            if seed and d in (915,33306):
                N=int(pari.ellglobalred(curve)[0])
                assert gcd(N,11*17)==1 and gcd(*(int(pari.ellcard(curve,p)) for p in (11,17)))==4
                central_value(pari,curve,co,*({915:('3.50611','3.50612'),
                                             33306:('4.6459','4.6522')}[d]))
    assert ranks=={1:43,2:31}
    print("74 open rational quotient models: rank one 43, rank two 31")
    print("89 direct PARI coefficient-prefix comparisons of length 1024 passed")


if __name__=='__main__':
    main()
