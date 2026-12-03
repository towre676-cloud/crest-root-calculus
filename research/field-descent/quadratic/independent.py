"""Independent linear-span enumeration of admissible square classes."""
from square_cover import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json,sys

def insert(basis,mask,rhs):
    while mask:
        j=mask.bit_length()-1
        if j not in basis:
            basis[j]=(mask,rhs)
            return
        a,b=basis[j]
        mask^=a
        rhs^=b
    assert rhs==0

def equations(patterns,size):
    # Translate to a vector space and find every linear identity on this local set.
    basis={}
    first=patterns[0]
    for v in patterns[1:]:
        insert(basis,v^first,0)
    for j in range(size):
        if j in basis:continue
        c=1<<j
        for k in sorted(basis):
            if (basis[k][0]&c).bit_count()%2:c|=1<<k
        assert all(((a^first)&c).bit_count()%2==0 for a in patterns)
        yield c,(first&c).bit_count()%2

def affine(constraints,n):
    eq={}
    checks=[]
    for name,mat,allowed in constraints:
        rows=[m<<(j*n) for m in mat for j in range(5)]
        patterns=[sum(a<<(5*i) for i,a in enumerate(pattern)) for pattern in allowed]
        for mask,rhs in equations(patterns,len(rows)):
            insert(eq,reduce(xor,(rows[i] for i in bits(mask)),0),rhs)
        checks.append((rows,set(patterns)))
    free=[j for j in range(5*n) if j not in eq]
    origin=0
    vectors=[1<<j for j in free]
    for k in sorted(eq):
        a,b=eq[k]
        if ((a&origin).bit_count()%2)^b:origin|=1<<k
        for i,w in enumerate(vectors):
            if (a&w).bit_count()%2:vectors[i]|=1<<k
    def image(w,rows):
        return sum(((w&r).bit_count()%2)<<j for j,r in enumerate(rows))
    assert len(free)<=24
    states=[origin]
    for t in vectors:states.extend([w^t for w in states])
    for rows,allowed in sorted(checks,key=lambda a:len(a[1])):
        states=[w for w in states if image(w,rows) in allowed]
    return len(free),sorted(tuple((z>>(i*n))%2**n for i in range(5)) for z in states)

def check(record):
    s,d,c=record["key"]
    basis=[p.Mod(p(z),v*v-d) for z in record['basis']]
    K=field(d)
    S=rational_support(s,c,d)
    constraints=[]
    if d>0:constraints.append(('real',*real_constraint(s,c,basis,d)))
    for q in sorted(set(S)|set(primes(47)),reverse=True):
        for j,P in enumerate(p.idealprimedec(K,q)):
            if q not in S and q**int(P[3])>150:continue
            item=Place(K,P).constraint(s,c,basis)
            if item:constraints.append((f'{q}.{j}',*item))
    dim,paths=affine(constraints,len(basis))
    assert paths==[tuple(a['path']) for a in record['records']],(record["key"],len(paths))
