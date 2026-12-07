#!/usr/bin/env python3
"""Exact symmetry and residue-field screen for the Inert-17 frontier.
Standard-library Python; no rank computations or new completeness claims.
Run with assertions enabled: python symmetry_screen.py
"""
import csv, gzip, hashlib, json, math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CLOSED = {(12,-3,-1), (7,-7,-7)}

def sf(n):
    assert n
    result = -1 if n < 0 else 1
    n = abs(n); q = 2
    while q*q <= n:
        e = 0
        while n % q == 0: n //= q; e ^= 1
        if e: result *= q
        q += 1
    return result*n

def square_in_quadratic(n, d): return sf(n) in (1, d)
def prime(p): return p > 1 and all(p % j for j in range(2, math.isqrt(p)+1))
def good_inert(s,d,c,p):
    return (prime(p) and p > 3 and pow(d % p,(p-1)//2,p)==p-1
            and c*s*(s-1)*(s-2)*(s+1)*(2*s-1)*(s*s-s+1)%p != 0)
def select_prime(s,d,c):
    if good_inert(s,d,c,17): return 17
    return next(p for p in range(5,1000) if p%3==2 and good_inert(s,d,c,p))

class Field:
    def __init__(self,p,d): self.p,self.d=p,d%p
    def k(self,x): return (x%self.p,0)
    def add(self,x,y): return tuple((a+b)%self.p for a,b in zip(x,y))
    def neg(self,x): return tuple(-a%self.p for a in x)
    def sub(self,x,y): return self.add(x,self.neg(y))
    def mul(self,x,y):
        a,b=x; c,d=y; p=self.p
        return ((a*c+self.d*b*d)%p,(a*d+b*c)%p)
    def power(self,x,n):
        r=self.k(1)
        while n:
            if n&1:r=self.mul(r,x)
            x=self.mul(x,x); n//=2
        return r
    def div(self,x,y):
        assert y!=self.k(0)
        return self.mul(x,self.power(y,self.p*self.p-2))
    def prod(self,xs):
        r=self.k(1)
        for x in xs:r=self.mul(r,x)
        return r

def residue_screen(s,d,c,p):
    F=Field(p,d); k=F.k; add=F.add; sub=F.sub; mul=F.mul; div=F.div
    els=[(a,b) for a in range(p) for b in range(p)]
    z,one=k(0),k(1)
    squares={mul(a,a) for a in els}; cubes={F.power(a,3) for a in els}
    delta=next(a for a in els if mul(a,a)==k(-3))
    assert delta[1]!=0 # selected primes are 2 mod 3
    ram={mul(k(3),delta),mul(k(-3),delta)}
    A=s*(s-1); B=(s-2)*(s+1)*(2*s-1); M=s*s-s+1
    assert 4*M**3-27*A*A==B*B
    fibres=Counter()
    admissible={None} # infinity; leading coefficient c*A^2 is a square in Fp^2
    for v in els:
        factors=[sub(v,k(s)),add(v,k(s-1)),sub(mul(k(s),v),one),
                 sub(mul(k(s-1),v),k(s)),add(mul(k(s-1),v),one),
                 sub(mul(k(s),v),k(s-1))]
        S=mul(k(c),F.prod(factors))
        q=add(sub(mul(v,v),v),one); t0=mul(v,sub(one,v))
        assert S==mul(k(c),sub(mul(k(A*A),F.power(q,3)),mul(k(M**3),F.power(t0,2))))
        if S not in squares: continue
        admissible.add(v)
        if v in (z,one): continue
        T=div(F.prod([sub(v,k(2)),add(v,one),sub(mul(k(2),v),one)]),t0)
        assert mul(k(4),div(S,F.power(t0,2)))==mul(k(c),sub(mul(k(A*A),mul(T,T)),k(B*B)))
        fibres[T]+=1
    conic=set(); lifted=set()
    for T in els:
        V2=mul(k(c),sub(mul(k(A*A),mul(T,T)),k(B*B)))
        if V2 not in squares: continue
        conic.add(T)
        if T in ram or div(add(T,mul(k(3),delta)),sub(T,mul(k(3),delta))) in cubes:
            lifted.add(T)
    assert lifted==set(fibres)
    assert all(n==(1 if t in ram else 3) for t,n in fibres.items())
    assert ram<=lifted
    assert len(admissible)==sum(fibres.values())+3
    def rho(v):
        if v is None:return z
        if v==one:return None
        return div(one,sub(one,v))
    def r(v):return None if v is None else sub(one,v)
    def sigma(v):return None if v is None else (v[0],-v[1]%p)
    def orbits(ops):
        seen=set();counts=Counter()
        for v in admissible:
            if v in seen:continue
            orb={v}; stack=[v]
            while stack:
                w=stack.pop()
                for f in ops:
                    x=f(w); assert x in admissible
                    if x not in orb:orb.add(x);stack.append(x)
            seen|=orb;counts[len(orb)]+=1
        assert sum(n*m for n,m in counts.items())==len(admissible)
        return counts
    orbs=orbits([rho,r]); joint=orbits([rho,r,sigma]);
    assert orbs[2]==1 and orbs[3]==2 and set(orbs)<={2,3,6}
    return dict(p=p,local_abscissae=len(admissible),finite_conic_T=len(conic),
                cubic_lift_T=len(lifted),cubic_rejected_T=len(conic-lifted),
                S3_orbits=sum(orbs.values()),S3_Galois_orbits=sum(joint.values()),
                orbit_size2=orbs[2],orbit_size3=orbs[3],orbit_size6=orbs[6])

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    original=ROOT/'targets.json.gz'
    rows=json.loads(gzip.decompress(original.read_bytes()))
    assert len(rows)==297
    old=[r for r in rows if not r['complete']]; assert len(old)==29
    assert CLOSED<=set(tuple(r['key']) for r in old)
    records=[]
    for row in old:
        s,d,c=row['key']
        if (s,d,c) in CLOSED:continue
        plus=square_in_quadratic(c,d); minus=square_in_quadratic(-c,d)
        rho=(d==-3 and square_in_quadratic(-c*(s*s-s+1),d))
        p=select_prime(s,d,c)
        records.append(dict(s=s,d=d,c=c,plus_global=int(plus),minus_global=int(minus),
                            rho_global=int(rho),rho_value_squareclass=sf(-c*(s*s-s+1)),
                            open_squareclass_paths=len(row['unresolved']),
                            missing_rational_twists=';'.join(map(str,row['missing_twists'])),
                            **residue_screen(s,d,c,p)))
    assert len(records)==27
    assert sum(not r['rho_global'] for r in records)==27
    assert sum(not r['plus_global'] for r in records)==15
    assert sum(not r['minus_global'] for r in records)==10
    assert sum(not(r['plus_global'] or r['minus_global'] or r['rho_global']) for r in records)==3
    assert sum(r['p']==17 for r in records)==4
    # Regress the two target models of the original proof, including the twist-equivalent seed 18.
    for s,d,c in sorted(CLOSED):
        assert good_inert(s,d,c,17); print('original regression',s,d,c,residue_screen(s,d,c,17))
    with (ROOT/'symmetry_frontier.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys());w.writeheader();w.writerows(records)
    totals={key:sum(r[key] for r in records) for key in ('local_abscissae','finite_conic_T','cubic_lift_T','cubic_rejected_T','S3_orbits','S3_Galois_orbits')}
    print('source sha256',hashlib.sha256(original.read_bytes()).hexdigest())
    print('27 unresolved targets; 27 order-three fixed orbits globally empty; 3 all-special empty')
    print('primes',dict(sorted(Counter(r['p'] for r in records).items())))
    print('finite residue totals',totals)
    for r in records:
        print(r['s'],r['d'],r['c'],'prime',r['p'],'local v',r['local_abscissae'],'S3',r['S3_orbits'],'joint',r['S3_Galois_orbits'],'cube',f"{r['cubic_lift_T']}/{r['finite_conic_T']}")
    print('PASS: exact finite-field identity, lift, fibre and orbit checks. No new global completion.')
if __name__=='__main__':main()
