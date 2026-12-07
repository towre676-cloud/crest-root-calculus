"""Two exact point-list extensions of the inert-17 base-field theorem.

Standard library. Reuses the published elementary split 2-descent bound.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
FD = HERE.parent
ARCHIVE = FD.parent / "recovered/2026-12-07/inert17-invariant-prime113-two-closures"
sys.path.insert(0, str(ARCHIVE))
from rank_screen import bounds, elliptic_roots, prime_factors, sf


def certify(seed, s, c, radicands, split_primes):
    characters = {1}
    for d in radicands:
        assert sf(d) == d and d not in characters
        characters |= {sf(d*h) for h in characters}
    assert len(characters) == 2**len(radicands)
    f = [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,1-s)]
    roots = elliptic_roots(s,c)
    for h in sorted(characters - {1,radicands[0]}):
        selmer = bounds(elliptic_roots(s, sf(c*h)))
        assert selmer["rank_upper"] == 0 and len(selmer["selmer"]) == 4
        print("seed",seed,"character",h,"Selmer classes",selmer["selmer"])
    orders = []
    for q in split_primes:
        assert q > 2 and prime_factors(q) == [q]
        assert all(pow(d % q,(q-1)//2,q)==1 for d in radicands)
        assert c % q and all((a*d-b*e)%q for (a,b),(e,d) in combinations(f,2))
        assert len({e%q for e in roots})==3
        squares = {i*i%q for i in range(1,q)}
        n = 1
        for x in range(q):
            rhs = prod(x-e for e in roots) % q
            n += 1 if rhs==0 else 2*int(rhs in squares)
        orders.append(n*n)
        print("seed",seed,"split prime",q,"elliptic order",n,"Jacobian order",n*n)
    assert gcd(*orders)==16
    # Pull exactly the already complete list from the original normalized field.
    import gzip
    with gzip.open(FD/"census.json.gz") as stream:
        rows=json.load(stream)
    row, = (r for r in rows if r["seed"]==seed and r["field"]==[-radicands[0],0,1])
    assert row["status"]=="complete" and row["total"]==12 and len(row["affine_points"])==11
    xs = list(map(lambda pt: tuple(map(Fraction,pt)), row["affine_points"]))
    assert len(set(xs))==11
    for x,y in xs:
        assert y*y==sum(a*x**i for i,a in enumerate(row["f"]))
    assert prod(a for a,b in f)*c == row["f"][0]
    # Full polynomial identity in original coordinates by degree-six interpolation.
    for x in range(7):
        assert c*prod(a+(a*s+b)*x for a,b in f)==sum(t*x**i for i,t in enumerate(row["f"]))
    print("seed",seed,"field radicands",radicands,"one infinity and affine points",row["affine_points"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    certify(18,7,1,[-7,3,5],[11,421])
    certify(7,12,-1,[-3,10],[31,37])
