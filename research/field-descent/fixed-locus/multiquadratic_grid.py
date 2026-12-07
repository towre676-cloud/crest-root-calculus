"""Certify 43 octic field/curve lists by character descent and reduction.

Run from research/field-descent/fixed-locus. Requires PARI and cypari2.
Use --json to regenerate the complete field, character, prime and point table.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, prod
from pathlib import Path
import gzip
import json

from cypari2 import Pari


TARGETS = [
    (18,7,1,-7,(-1,2,3,5,11,13,17),11),
    (7,12,-1,-3,(-1,2,5,7,11,13,17,23),32),
]


def verify(pari, base_row, shape, scale, base, generators, expected):
    # The basis outside the base field omits its distinctive odd prime.
    assert abs(base) in (3,7) and abs(base) not in generators
    assert generators[0] == -1
    assert all(pari.isprime(q) for q in generators[1:])
    assert len(set(generators)) == len(generators)
    assert base_row["total"] == 12 and base_row["status"] == "complete"
    coeffs = base_row["f"]
    points = {tuple(map(Fraction,P)) for P in base_row["affine_points"]}
    assert len(points)==11 and all(y*y==sum(c*x**i for i,c in enumerate(coeffs)) for x,y in points)
    f = pari.Polrev(coeffs)
    assert f.poldegree() == 5
    forms = [(1,-shape),(1,shape-1),(shape,-1),(shape-1,-shape),(shape-1,1),(shape,1-shape)]
    x = pari("x")
    assert f == scale*prod(a+(a*shape+b)*x for a,b in forms)
    bad = 2*int(f.poldisc())*int(f.pollead())
    a,b,c = [scale*r for r in ((shape*(shape-1))**3, shape**3, -(shape-1)**3)]
    twist = -coeffs[0]
    u = twist*x*(1-x)
    sextic = sum(z*(x-shape)**(6-i) for i,z in enumerate(coeffs))
    assert twist**2*sextic == (u-a)*(u-b)*(u-c)
    assert sextic == sextic.subst(x,1/(1-x))*(1-x)**6
    E = pari.ellinit([0,-a-b-c,0,a*b+b*c+c*a,-a*b*c])
    bad *= int(E.disc())
    E = E.ellminimalmodel()[0]

    @lru_cache(None)
    def rank_zero(h):
        F = pari.elltwist(E,pari.quaddisc(h))
        return pari.ellrootno(F)==1 and list(pari.ellrank(F)[:2])==[0,0]

    values = [prod(q for b,q in enumerate(generators) if (i>>b)&1)
              for i in range(1<<len(generators))]
    verified = {i for i,h in enumerate(values) if i and rank_zero(h) and rank_zero(base*h)}
    # Three nonzero lines specify a two-dimensional subspace of the finite
    # F2 basis. Adjoining the independent base class produces an octic field.
    planes = {tuple(sorted([i,j,i^j])) for i,j in combinations(verified,2) if i^j in verified}
    assert len(planes) == expected
    prime_table = [int(p) for p in pari.primes(3,10000) if bad % int(p)]

    @lru_cache(None)
    def cardinality(p):
        count = int(pari.ellcard(E,p))
        x = pari("x")
        cp = pari.hyperellcharpoly(pari.Mod(1,p)*f)
        assert cp == (x*x-(p+1-count)*x+p)**2
        return count

    data = []
    char_spaces = set()
    for plane in sorted(planes):
        lifts = sorted([values[k] for k in plane],key=lambda d:(abs(d),d))
        ds = [base]+lifts[:2]
        chars = sorted([h for a in lifts for h in (a,base*a)])
        assert len(set(chars+[1,base]))==8 and tuple(chars) not in char_spaces
        char_spaces.add(tuple(chars))
        assert all(rank_zero(h) for h in chars)
        current = 0
        witnesses = []
        for p in prime_table:
            if any(pari.kronecker(h,p)!=1 for h in ds):
                continue
            n = cardinality(p)
            divisor = gcd(current,n*n)
            if divisor != current:
                witnesses.append(dict(prime=p,elliptic_order=n,jacobian_order=n*n))
                current = divisor
            if divisor==16:
                break
        assert current==16
        data.append(dict(radicands=ds,additional_characters=chars,split_good_reductions=witnesses))
    return dict(seed=base_row["seed"],shape=shape,scale=scale,
                polynomial_ascending=coeffs,points=base_row["affine_points"],infinity=1,fields=data)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,default=Path(__file__).resolve().parents[2])
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    with gzip.open(args.research/"field-descent/census.json.gz") as stream:
        census = json.load(stream)
    menu = json.loads((args.research/"parallel-perspectivity/full-menu/index.json").read_text())
    assert len(menu)==1248 and max(len(row["field"])-1 for row in menu)==4
    menu_fields = {tuple(r["field"]) for r in menu}
    assert len(menu_fields)==13
    pari = Pari()
    pari.allocatemem(256000000,silent=True)
    data = []
    for seed,shape,scale,base,generators,expected in TARGETS:
        row, = [r for r in census if r["seed"]==seed and r["field"]==[-base,0,1]]
        proof = verify(pari,row,shape,scale,base,generators,expected)
        print("Seed",seed,len(proof["fields"]),"octic fields; 12 points each")
        data.append(proof)
    # A normal number field is Q-isomorphic to another subfield of Qbar only
    # when they coincide. For these fields, the full character set identifies it.
    keys = [frozenset([1,-7 if r["seed"]==18 else -3]+f["additional_characters"])
            for r in data for f in r["fields"]]
    assert len(set(keys))==len(keys)==43
    assert any(f["radicands"]==[-7,3,5] for f in data[0]["fields"])
    # Recheck the one prior quartic field separately, including menu isomorphism.
    x = pari("x")
    quartic, = pari.polcompositum(x*x+3,x*x-10)
    quartic_menu = [pari.Polrev(list(f)) for f in menu_fields if len(f)==5]
    assert quartic.poldegree()==4 and len(quartic_menu)==4
    assert all(not pari.nfisisom(quartic,f) for f in quartic_menu)
    s,c = 12,-1
    a,b,d = [c*r for r in ((s*(s-1))**3,s**3,-(s-1)**3)]
    E = pari.ellinit([0,-a-b-d,0,a*b+b*d+d*a,-a*b*d])
    assert all(list(pari.ellrank(pari.elltwist(E,pari.quaddisc(h)))[:2])==[0,0] for h in (10,-30))
    f = pari.Polrev(data[1]["polynomial_ascending"])
    orders = []
    for p,n in [(31,36),(37,40)]:
        assert pari.isprime(p) and all(pari.kronecker(h,p)==1 for h in (-3,10))
        assert int(f.pollead()*f.poldisc()*E.disc())%p and pari.ellcard(E,p)==n
        assert pari.hyperellcharpoly(pari.Mod(1,p)*f)==(x*x-(p+1-n)*x+p)**2
        orders.append(dict(prime=p,elliptic_order=n,jacobian_order=n*n))
    assert gcd(*(r["jacobian_order"] for r in orders))==16
    prior_quartic = dict(seed=7,radicands=[-3,10],additional_characters=[-30,10],
                         split_good_reductions=orders,complete_list_as_seed=7)
    print("43 distinct octic fields, including the prior seed-18 octic; 42 additional pairs")
    print("One prior seed-7 quartic independently verified; 44 total off-menu pairs in this receipt")
    if args.json:
        receipt = dict(octic_grids=data,prior_quartic=prior_quartic)
        args.json.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
