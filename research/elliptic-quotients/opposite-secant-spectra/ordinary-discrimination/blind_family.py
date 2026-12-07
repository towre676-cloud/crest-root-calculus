"""Exact matrix and finite shell certificates for the family c=17+24t."""
import argparse
import json
from pathlib import Path
import sys

from score_frozen import ARCHIVE, HERE, PANEL, check, det, inner, projective, transform

EDGES = (((0,1,0),(1,0,1)),((1,0,0),(1,1,2)))
N = ((-5,6,3),(-6,-9,-9),(0,0,9))
J = ((1,0,0),(0,1,1),(0,0,-1))
W_LEFT = ((9,3,0),(0,1,0),(0,0,3))
W_RIGHT = ((3,1,2),(0,3,0),(0,0,3))
U = ((-1,0,0),(-2,-1,-1),(0,0,1))


def form(c):
    return ((12,4,2),(4,12,6),(2,6,c))


def multiply(a,b):
    return [[sum(v*w for v,w in zip(x,y)) for y in zip(*b)] for x in a]


def scale(k,m):
    return [[k*t for t in r] for r in m]


def algebra():
    base = form(17)
    slope = ((0,0,0),(0,0,0),(0,0,1))
    for g in (base,slope):
        check(transform(g,N)==scale(81,g), "first ambient isometry")
        check(transform(g,J)==scale(1,g), "second ambient isometry")
    check(multiply(N,W_LEFT)==scale(9,multiply(W_RIGHT,U)) and abs(det(U))==1,
          "integral neighbour transport")
    check(abs(det(J))==1 and projective(tuple(sum(k*t for k,t in zip(r,EDGES[0][1]))
          for r in J))==EDGES[1][1], "second endpoint transport")
    # Three consecutive parameters exhaust all possible Gram matrices modulo 9.
    for t in range(3):
        g = form(17+24*t)
        for b,p in ((W_LEFT,EDGES[0][0]),(W_RIGHT,EDGES[1][0])):
            check(abs(det(b))==27, "scaled neighbour index")
            for x in zip(*b):
                if any(v%3 for v in x):
                    check(projective(x)==p and inner(g,x,x)%9==0,"fractional neighbour column")
                else:
                    check(inner(g,x,p)%9==0,"integral neighbour column")
    check(det(base)==128*(17-3) and det(form(18))-det(base)==128,"determinant pencil")
    for x in range(8):
        for y in range(8):
            for z in range(8):
                n=inner(base,(x,y,z),(x,y,z))
                check(n%4==z*z%4 and (z%2==0 or n%8==1), "norm residue support")


def prefix(t, enumerate_vectors):
    c = 17+24*t
    g = form(c)
    cap = max(c,max(PANEL))
    a, b = [[0]*(cap+1) for _ in range(2)]
    for x,y,z,n in enumerate_vectors(g,cap):
        if (x-z)%3==0:
            a[n]+=1
        if (y+z)%3==0:
            b[n]+=1
    # Unrelated integer coordinate boxes in the two child bases.
    left_basis = ((3,0,1),(0,1,0),(0,0,1))
    right_basis = ((1,0,0),(0,3,-1),(0,0,1))
    for basis, expected in ((left_basis,a),(right_basis,b)):
        observed = [0]*(cap+1)
        for _,_,_,n in enumerate_vectors(transform(g,basis),cap):
            observed[n]+=1
        check(observed==expected,"parent and child coefficient mismatch")
    first = next(n for n in range(1,cap+1) if a[n]!=b[n])
    check((first,a[first],b[first])==(c,0,2), "adaptive first difference")
    check(all(n%8==1 for n in range(1,cap+1) if a[n]!=b[n]), "wrong support")
    check(all(a[k]==b[k] for k in PANEL), "fixed panel separated a family member")
    return {"t":t,"child_determinant":9*det(g),"prefix_cap":cap,"first_difference":first,
            "first_counts":[a[first],b[first]], "frozen_counts":[[a[n],b[n]] for n in PANEL]}


def run(root):
    sys.path.insert(0,str(root/ARCHIVE))
    from replay import lattice_vectors
    algebra()
    cases = [*range(9),22,100,1000,10000]
    return {"parameters":"c=17+24t, t a nonnegative integer",
            "first_ordinary_norm":"c=D/1152+3","frozen_panel":PANEL,
            "certificates":{"first_isometry_times_nine":N,"second_isometry":J,
                            "scaled_left_basis":W_LEFT,"scaled_right_basis":W_RIGHT,
                            "integral_basis_change":U},
            "examples":[prefix(t,lattice_vectors) for t in cases]}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=next((d for d in HERE.parents if (d/ARCHIVE).is_dir()),None))
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.repo is None:
        parser.error("supply the repository root")
    result=run(args.repo.resolve())
    data=json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8")
    else:
        check(json.loads((HERE/"blind-family.json").read_text())==json.loads(data),"family receipt")
    print("Matrix identities verified. Counted",len(result["examples"]),
          "prefixes through child determinant",result["examples"][-1]["child_determinant"])
