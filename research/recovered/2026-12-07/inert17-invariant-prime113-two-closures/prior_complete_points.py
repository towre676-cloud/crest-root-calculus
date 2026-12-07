#!/usr/bin/env python3
"""Check exact point lists and transfer the two new normalized closures to pinned source rows.
Completeness relies on the analytic norm-height lemma and verified campaign receipts.
The reciprocal transfer uses the complete positive system of Pass IV.
"""
from campaign import *
from systems import forms as system_forms,equivalence
from basis_witnesses import card,lower
from rational_polynomial import mul as pmul
from pathlib import Path
from math import lcm
SOURCE='https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/field-descent/census.json.gz'
K2=[-2,0,1];K13=[-13,0,1];L2=[25,0,2,0,1]
# Extracted directly from the pinned source census (1248 rows; 991 complete).
ROWS=[(60,K2,[1,2],-1,[5,2,-2]),(89,K2,[1,2],-2,[5,2,-2]),(60,L2,[1,2],-1,[5,2,-2]),(89,L2,[1,2],-2,[5,2,-2]),(127,L2,[-6,-3],3,[5,2,-2]),(18,K13,[1,13],1,[7,13,1])]
BASE={3:[36,540,3113,8630,11501,5880],5:[400,10800,113139,578502,1449819,1428840],7:[1764,68796,1042397,7724782,28126601,40382160]}

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def ka(x,y):return tuple(a+b for a,b in zip(x,y))
def ks(k,x):return tuple(k*a for a in x)
def qi(x,F):
    n=F.norm(x);assert n;return x[0]/n,-x[1]/n
def powk(x,k,F):return reduce(F.mul,(x for _ in range(k)),(Q(1),Q(0)))
def sqrtK(x,F):
    a,b=x
    if not b:
        q=sqrtq(a)
        if q is not None:return q,Q(0)
        q=sqrtq(a/F.d)
        return None if q is None else (Q(0),q)
    n=sqrtq(F.norm(x))
    if n is None:return None
    for N in (n,-n):
        z=sqrtq((a+N)/2)
        if z:
            w=(z,b/(2*z))
            if F.mul(w,w)==x:return w
    return None

def quintic(s):
    fs=[(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,-(s-1))];f=[1]
    for a,b in fs:f=pmul(f,[a,a*s+b])
    while not f[-1]:f.pop()
    return f

def evalk(f,x,F):
    v=(Q(0),Q(0))
    for a in f[::-1]:v=ka(F.mul(v,x),(Q(a),Q(0)))
    return v

def orbit(v,F):
    one=(Q(1),Q(0));out=set()
    for _ in range(3):
        out|={v,sub(one,v)};v=qi(sub(one,v),F)
    assert len(out)==6
    return out

def rank_closure(key):
    s,d,c=key;H=json.load(open('height_'+'_'.join(map(str,key))+('_rational.json' if s==5 else '_both.json')))
    C=json.load(open('cover_'+'_'.join(map(str,key))+'.json'))
    assert all(r['status'] in ('rankzero','trace_empty','reflection') and (r['status']!='reflection' or len(r['common'])==1 and tuple(r['common'][0]) in REFS) for r in C['rows'])
    assert sum(r['status']=='reflection' for r in C['rows'])==6
    assert sum(r['status']=='reflection' and list(REF) in r['common'] for r in C['rows'])==2
    assert all(r['witness'] or r.get('height',{}).get('closed') for row in H['rational'] for r in row['cover'])
    rational=[]
    for row in H['rational']:
        for r in row['cover']:
            if not r['witness']:rational.extend(tuple(q) for q in r['height']['known'])
    assert len(set(rational))==3
    recs=[r for r in json.load(open('systems.json')) if tuple(r['key'])==key];assert len(recs)==2
    r=next(r for r in recs if r['status']=='locally_possible');assert all(x['status']=='local_empty' for x in recs if x is not r)
    t=Q(r['witnesses'][0]);assert all(sqrtq(a*t*t+b) for a,b in system_forms(key,r['scales']))
    if s==5:
        e=equivalence(system_forms((3,2,1),(2,14,14)),system_forms(key,r['scales']));assert e and e['inversion'] and Q(e['k'])==Q(3,2)
        assert Q(e['k'])/t==Q(1,2)
        # The old completed C_{3,1} has precisely two nonrational trace-one
        # abscissae, ±1/2 in its reflection parameter. The positive square system
        # implies a K-point because ABC has squareclass 2.
        old=[v for v in orbit((Q(1,2),Q(1,4)),Field(2)) if v[0]==Q(1,2)]
        assert set(old)=={(Q(1,2),Q(1,4)),(Q(1,2),Q(-1,4))}
        assert rank_closure((3,2,1))[1]==Q(1,2)
    else:
        assert len(H['reflection'])==2
        assert all(not x['height']['branch_residues'] and not x['height']['unresolved'] for x in H['reflection'])
        # Distinct split-prime assignments can give identical exact norm ratios.
        # Require a single exact aggregate pair for *all* paths, not a modular
        # coincidence. This ensures one root per disc across paths.
        aggregate=set()
        for x in H['reflection']:
            h=x['height'];assert len(h['rhs'])==1
            for vec in h['rhs'][0]['vectors']:
                terms={}
                for p,ex in zip(h['contents'],vec):
                    a,b=terms.get(p['q'],(0,0));terms[p['q']]=(a+ex[0]*p['f'],b+ex[1]*p['f'])
                aggregate.add(tuple(sorted(terms.items())))
        assert len(aggregate)==1
        M=next(x for x in json.load(open('mw_results.json')) if tuple(x['key'])==key);assert M['closed'] and set(M['remaining'])==set(M['known'])
        assert set(map(tuple,M['discs']))=={(r['chart'],r['disc']) for x in H['reflection'] for r in x['height']['survivors']}
    return rational,t

def generate(key):
    s,d,c=key;F=Field(d);f=[c*x for x in quintic(s)];assert quintic(s)==BASE[s]
    rational,t=rank_closure(key);forms=[(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,-(s-1))]
    xs=set()
    # Rational branch points, with v=s mapped to the unique point at infinity.
    for a,b in forms:
        v=Q(-b,a)
        if v!=s:xs.add((1/(v-s),Q(0)))
    for A,B in rational:
        if B==0:xs.add((Q(0),Q(0)))
        else:xs.add((1/(Q(A,B)-s),Q(0)))
    assert len(xs)==8
    nonr=orbit((Q(1,2),t/2),F)
    assert {v for v in nonr if v[0]==Q(1,2)}=={(Q(1,2),t/2),(Q(1,2),-t/2)}
    for v in nonr:xs.add(qi(sub(v,(Q(s),Q(0))),F))
    assert len(xs)==14
    pts=set()
    for x in xs:
        y=sqrtK(evalk(f,x,F),F);assert y is not None and F.mul(y,y)==evalk(f,x,F)
        pts|={(x,y),(x,ks(-1,y))}
    assert len(pts)==23 and sum(x[1]!=0 for x,y in pts)==12
    # Verify quotient polynomial identity using exact polynomial arithmetic.
    from rational_polynomial import add as pa,scl as ps
    vF=[1]
    for a,b in forms:vF=pmul(vF,[b,a])
    D=-c*(s*(s-1))**2;X=[0,D,-D];P=[1]
    for e in elliptic_roots(s,c):P=pmul(P,pa(X,[-e]))
    assert P==ps(D*D*c,vF)
    print('normalized',key,'24 exact points; t',t,flush=True)
    return pts,f

def mul(x,y,pol):
    n=len(pol)-1;v=[Q(0)]*(2*n-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):v[i+j]+=a*b
    for i in range(2*n-2,n-1,-1):
        for j,a in enumerate(pol[:-1]):v[i-n+j]-=a*v[i]
    return tuple(v[:n])
def const(n,pol):return (Q(n),)+(Q(0),)*(len(pol)-2)
def evalpoly(f,x,pol):
    v=const(0,pol)
    for a in f[::-1]:v=ka(mul(v,x,pol),const(a,pol))
    return v

def main():
    for key in ((3,2,1),(3,2,-2)):generate(key)
    jobs={(5,2,-2):generate((5,2,-2)),(7,13,1):generate((7,13,1))}
    s=5;E=elliptic_roots(s,-2);pr=[]
    for c,r in [(-2,1),(-1,1),(6,0),(3,0)]:
        assert bounds(elliptic_roots(s,c))['rank_upper']==r
        if r:assert lower(s,c)['rank_lower']==r
    F=Campaign(5,2,-2).forms
    for p in (31,73):
        assert prime_factors(p)==[p] and all(pow(a%p,(p-1)//2,p)==1 for a in [2,-3])
        assert len({e%p for e in E})==3 and all((a*d-b*c)%p for (a,b),(c,d) in combinations(F,2))
        n=card(E,p);pr.append([p,n,n*n])
    assert gcd(*(r[2] for r in pr))==16
    rows=[]
    for seed,pol,active,tw,key0 in ROWS:
        key=tuple(key0);s,d,c=key;pts,f=jobs[key]
        a=(Q(0),Q(3,10),Q(0),Q(-1,10)) if pol==L2 else (Q(0),Q(1))
        assert mul(a,a,pol)==const(d,pol)
        b=(Q(0),Q(7,10),Q(0),Q(1,10)) if pol==L2 else None
        if b:assert mul(b,b,pol)==const(-3,pol) and ka(a,b)==(Q(0),Q(1),Q(0),Q(0))
        if key==(7,13,1):h=const(1,pol)
        elif tw==-2:h=const(1,pol)
        elif tw==-1:h=ks(Q(1,2),a)
        else:h=ks(Q(1,2),mul(a,b,pol));assert tw==3
        assert mul(h,h,pol)==const(Q(tw,c),pol)
        ff=[tw*v for v in BASE[s]];P=set()
        for x,y in pts:
            X=ka(const(x[0],pol),ks(x[1],a));Y=mul(h,ka(const(y[0],pol),ks(y[1],a)),pol)
            assert mul(Y,Y,pol)==evalpoly(ff,X,pol);P.add((X,Y))
        assert len(P)==23
        den=lcm(*(v.denominator for x,y in P for v in x))
        rows.append(dict(seed=seed,field_polynomial_ascending=pol,source_status='open',source_target=key,source_active_characters=active,coefficients_ascending=ff,points_at_infinity=1,total_projective=24,common_x_denominator_in_power_basis=den,affine_points=[dict(x=list(map(str,x)),y=list(map(str,y))) for x,y in sorted(P)]))
        print('transfer',seed,pol,24,'denominator',den,flush=True)
    json.dump(dict(source=SOURCE,source_completed=991,prior_passes_added=10,additional_rows=len(rows),certified_total=1001+len(rows),open_remaining=1248-1001-len(rows),jacobian_torsion_reductions=pr,rows=rows),open('six_completed_rows.json','w'),indent=2)
    print('TRANSFER PASS; 1007/1248 with passes IV-V',flush=True)
if __name__=='__main__':main()
