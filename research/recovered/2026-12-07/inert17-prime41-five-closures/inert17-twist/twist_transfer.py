"""Verify the point lists, rank and biquadratic transfer; read freshly regenerated receipts."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod,gcd,lcm,isqrt
import json
from exact_orbit import (elt,F,f,sqrtK,powr,mul as kmul,inv as kinv,add as kadd,neg as kneg,rho,refl,path,fmt)
from census_transfer import add,scale,mul,const,evaluate
from rank_screen import bounds,elliptic_roots,prime_factors
from basis_witnesses import card,lower,formal_witness
from real_cover import FORMS
SOURCE='https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/field-descent/census.json.gz'
BASE=[36,540,3113,8630,11501,5880];K=[-2,0,1];L=[1,0,-10,0,1]
# Original source row twists relative to base model; exact list read from source census.
ROWS=[(114,K,-1,[1,2]),(436,K,-2,[1,2]),(46,L,-3,[3,6]),(114,L,-1,[1,2]),(436,L,-2,[1,2])]
# System II dyadic impossibility, no denominator exceptions.
for m,n in [(i,1) for i in range(256)]+[(1,i) for i in range(0,256,2)]:
    sq={i*i%256 for i in range(256)}
    assert any(v%256 not in sq for v in (14*(25*n*n-2*m*m),2*(18*m*m-n*n),7*(2*m*m-4*n*n)))
print('dyadic exclusion PASS')
B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,-2]);assert formal_witness(3,2,-2)==B
cov=json.load(open('twist_cover.json'))['paths'];assert len(cov)==15
assert sum(r['status']=='rankzero' for r in cov)==6 and sum(r['status']=='trace_empty' for r in cov)==3
assert all(r['common'] in ([[1,-1,0,-1]],[[0,1,1,0]],[[1,0,1,-1]]) for r in cov if r['status']=='open')
open_paths={tuple(r['path']) for r in cov if r['status']=='open'};assert len(open_paths)==6
height=json.load(open('twist_reflection_height.json'));assert len(height)==2
M=11**5;known={5*pow(3,-1,M)%M,-5*pow(3,-1,M)%M};other={20,101}
for r in height:
    assert len(r['rhs'])==1 and r['counts']==[4]*4
    assert {t for ch,t in r['survivors'] if t%121 not in other}==known
    assert {t%121 for ch,t in r['survivors'] if t not in known}==other
    assert all(ch==0 and D[0] and n==1 for ch,t,v,D,n in r['derivatives'])
mr=json.load(open('twist_mw.json'));assert mr['open']==[5,4,4,2,2] and mr['known']==[1]*5
assert mr['primes'][-1]['prime']==41 and mr['primes'][-1]['matches']==[0,2]
rr=json.load(open('twist_rational_complete.json'));assert len(rr['certificates'])==3
# Verify exact orbit and rational points.
v=elt(Q(1,2),Q(5,6));w=elt(Q(245,18));assert powr(w,2)==kmul(elt(-2),F(v));P=(v,w);pts=set();paths=set();orb=[]
for _ in range(3):
    for v,w in [P,refl(*P)]:
        assert powr(w,2)==kmul(elt(-2),F(v));x=kinv(kadd(v,elt(-3)));y=kmul(w,powr(x,3));assert powr(y,2)==kmul(elt(-2),f(x));assert x[1]
        pts|={(x,y),(x,kneg(y))};p=path(v);paths.add(tuple(p));orb.append(dict(x=fmt(x),y=fmt(y),path=p))
    P=rho(*P)
assert len(pts)==12 and paths==open_paths
known_rational=[]
for s in ['-1','-1/4','-1/5','-2/3','-2/5','-2/7','-3/7','-3/8']:
    x=elt(Q(s));y=sqrtK(kmul(elt(-2),f(x)));assert y is not None;pts|={(x,y),(x,kneg(y))};known_rational.append(dict(x=fmt(x),y=fmt(y)))
assert len(pts)==23 and len({x for x,y in pts})==14
json.dump(dict(key=[3,2,-2],rational=known_rational,orbit=orb,total=24),open('twist_exact_points.json','w'),indent=2)
# Isogeny to E^2, vanishing extra character ranks.
for c,r in [(-2,1),(-1,1),(-6,0),(-3,0)]:
    assert bounds(elliptic_roots(3,c))['rank_upper']==r
    if r:assert lower(3,c)['rank_lower']==r
E=elliptic_roots(3,-2);pr=[]
for p in (23,73):
    assert prime_factors(p)==[p] and all(pow(a,(p-1)//2,p)==1 for a in (2,3))
    assert len({e%p for e in E})==3 and all((a*d-b*c)%p for (a,b),(c,d) in combinations(FORMS,2))
    n=card(E,p);pr.append([p,n,n*n])
assert pr==[[23,24,576],[73,76,5776]] and gcd(*(r[2] for r in pr))==16
out=[]
for seed,pol,tw,active in ROWS:
    a=(Q(0),Q(-9,2),Q(0),Q(1,2)) if pol==L else (Q(0),Q(1))
    assert mul(a,a,pol)==const(2,pol)
    b=(Q(0),Q(11,2),Q(0),Q(-1,2)) if pol==L else None
    if b:assert mul(b,b,pol)==const(3,pol) and add(a,b)==(Q(0),Q(1),Q(0),Q(0))
    # y scales by sqrt(tw/(-2)).
    h=const(1,pol) if tw==-2 else scale(Q(1,2),a) if tw==-1 else scale(Q(1,2),mul(a,b,pol))
    assert mul(h,h,pol)==const(Q(tw,-2),pol)
    coeff=[tw*v for v in BASE];pointset=set()
    for x,y in pts:
        X=add(const(x[0],pol),scale(x[1],a));Y=mul(h,add(const(y[0],pol),scale(y[1],a)),pol)
        assert mul(Y,Y,pol)==evaluate(coeff,X,pol);pointset.add((X,Y))
    assert len(pointset)==23
    den=lcm(*(v.denominator for x,y in pointset for v in x))
    out.append(dict(seed=seed,field_polynomial_ascending=pol,source_status='open',source_target=[3,2,-2],source_active_characters=active,coefficients_ascending=coeff,points_at_infinity=1,total_projective=24,common_x_denominator_in_power_basis=den,affine_points=[dict(x=list(map(str,x)),y=list(map(str,y))) for x,y in sorted(pointset)]))
    print('complete',seed,pol,24,'den',den,flush=True)
json.dump(dict(source=SOURCE,source_completed=991,prior_pass_added=5,additional_rows=5,certified_total=1001,open_remaining=247,rank_bounds={'-2':1,'-1':1,'-6':0,'-3':0},jacobian_torsion_reductions=pr,rows=out),open('twist_five_completed_rows.json','w'),indent=2)
print('TRANSFER PASS; 1001/1248 including pass IV')
