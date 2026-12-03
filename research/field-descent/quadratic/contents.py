"""Certified local Kummer contents for the three seed-62 projections."""
from square_cover import *
from collections import Counter
import json
x=p('x')
def twice(U,V):
    return ((U**2-15552*V**2)**2-4*373248*(2*U-470*V)*V**3,
            4*V*(U**3-470*U**2*V+15552*U*V**2+373248*V**3))

def images(A,B):
    return [twice(*twice(-72*C*(D-C),D**2)) for C,D in ((A,B),(B,B-A),(B-A,-A))]
def partition(place,basis,paths):
    K=place.K
    prime=place.uniform
    q=place.q
    root=p.nfbasistoalg(K,p.Col([0,1]))
    digits=[p(i)+j*root for i in range(q) for j in range(q if place.f==2 else 1)]
    allowed={}
    for idx,path in enumerate(paths):
        cs=tuple(place.code(prod((basis[j] for j in bits(k)),start=p(1))) for k in path)
        allowed.setdefault(cs,[]).append(idx)
    by_class=[set() for _ in paths]
    counts=Counter()
    for rev in [False,True]:
        A,B=(p(1),x) if rev else (x,p(1))
        polys=images(A,B)
        stack=[(p(0),int(rev))]
        while stack:
            z,n=stack.pop()
            assert n<=25
            A,B=(p(1),z) if rev else (z,p(1))
            vals=[a*A+b*B for a,b in forms(3)]
            unknown=[j for j,t in enumerate(vals) if not t or place.val(t)+place.precision>n]
            if len(unknown)<=1:
                cs=[place.code(t) if j not in unknown else 0 for j,t in enumerate(vals)]
                forced=reduce(xor,cs,place.code(p(2)))
                if unknown:cs[unknown[0]]=forced
                elif forced:
                    counts['excluded']+=1
                    continue
                code=tuple(w^cs[-1] for w in cs[:-1])
                if code not in allowed:
                    counts['excluded']+=1
                    continue
                weights=[]
                smooth=[]
                for pair in polys:
                    shifts=[p.subst(h,x,z+prime**n*x) for h in pair]
                    N,H=(g.polcoef(0) for g in shifts)
                    e=min(place.val(u) for u in (N,H) if u)
                    if any(place.val(t)<=e for g in shifts for t in list(g.Vec())[:-1] if t):
                        break
                    weights.append(e)
                    if not H or place.val(H)>e:
                        smooth.append(True)
                    else:
                        dx=3*N*N-940*N*H+15552*H**2
                        fy=4*(N**3-470*N*N*H+15552*N*H*H+373248*H**3)
                        smooth.append(bool((dx and place.val(dx)==2*e) or (fy and place.val(fy)==3*e)))
                if len(weights)==3:
                    counts['kept']+=1
                    for j in allowed[code]:by_class[j].add((tuple(weights),tuple(smooth)))
                    continue
            counts['split']+=1
            stack.extend((z+prime**n*a,n+1) for a in digits)
    return [sorted(s) for s in by_class],dict(counts)
def main():
    basis,paths,_=cover(3,-1,2,17)
    assert len(paths)==6
    K=field(-1)
    data={}
    for q in [2,3,5,7]:
        for j,P in enumerate(p.idealprimedec(K,q)):
            place=Place(K,P)
            table,counts=partition(place,basis,paths)
            data[f'{q}.{j}']=dict(prime=str(p.lift(place.uniform)),counts=counts,classes=table)
    return dict(basis=[str(p.lift(g)) for g in basis],paths=paths,data=data)
if __name__=='__main__':print(json.dumps(main(),indent=2))
