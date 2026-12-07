"""Transfer the completed (3,2,1) target to all five source rows; verify exact point lists."""
import json
from fractions import Fraction as Q
from itertools import combinations
from functools import reduce
from math import prod,gcd,lcm
from rank_screen import bounds,elliptic_roots,prime_factors
from basis_witnesses import card,lower
from real_cover import FORMS
from exact_orbit import f,elt,powr

BASE=[36,540,3113,8630,11501,5880]
L=[25,0,2,0,1];K=[-2,0,1]
ROWS=[(33,K,1),(62,K,2),(33,L,1),(46,L,-3),(62,L,2)]
# Original census exact mapping, extracted from commit 4994880b5018e58feae2cc3454df71eb13b57557.
SOURCE='https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/field-descent/census.json.gz'

def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(n,x):return tuple(n*a for a in x)
def mul(x,y,pol):
    n=len(pol)-1;v=[Q(0)]*(2*n-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):v[i+j]+=a*b
    for i in range(2*n-2,n-1,-1):
        for j,a in enumerate(pol[:-1]):v[i-n+j]-=a*v[i]
    return tuple(v[:n])
def const(n,pol):return (Q(n),)+(Q(0),)*(len(pol)-2)
def evaluate(coeff,x,pol):
    r=const(0,pol)
    for a in coeff[::-1]:r=add(mul(r,x,pol),const(a,pol))
    return r

def parse(x):return tuple(map(Q,x))
def main():
    # Check the complete target point witnesses and terminal exclusion receipt.
    iso=json.load(open('final_isolation_3_2_1.json'))
    end=json.load(open('prime83_certificate.json'));assert end['open_discs']==[16,105] and not any(x[1:]==end['open_coordinates'] for x in end['admissible_reductions'])
    assert sorted(r['t_mod_p2'] for r in iso if not r['known'])==end['open_discs']
    rc=json.load(open('rational_complete.json'));assert len(rc['certificates'])==3
    orbit=json.load(open('exact_orbit_3_2_1.json'));P=set()
    for row in orbit['known_rational_x']+orbit['orbit']:
        x,y=parse(row['x']),parse(row['y']);assert powr(y,2)==f(x)
        P.add((x,y));P.add((x,tuple(-a for a in y)))
    assert len(P)==23 and len({x for x,y in P})==14
    # Character ranks and good-reduction torsion proof.
    for c,r in [(1,1),(2,1),(-3,0),(-6,0)]:
        assert bounds(elliptic_roots(3,c))['rank_upper']==r
        if r:assert lower(3,c)['rank_lower']==r
    E=tuple(sorted(elliptic_roots(3,1)));pr=[]
    for p in [31,73]:
        assert prime_factors(p)==[p] and all(pow(a%p,(p-1)//2,p)==1 for a in [2,-3])
        assert len({e%p for e in E})==3
        # Good reduction of the genus-two model: all 6 branch forms remain distinct.
        assert all((a*d-b*c)%p for (a,b),(c,d) in combinations(FORMS,2))
        n=card(E,p);pr.append([p,n,n*n])
    assert pr==[[31,40,1600],[73,76,5776]] and gcd(*(r[2] for r in pr))==16
    rows=[]
    for seed,pol,tw in ROWS:
        # In L=T^4+2T^2+25, sqrt2=(3T-T^3)/10, sqrt(-3)=(7T+T^3)/10.
        a=(Q(0),Q(3,10),Q(0),Q(-1,10)) if pol==L else (Q(0),Q(1))
        b=(Q(0),Q(7,10),Q(0),Q(1,10)) if pol==L else None
        assert mul(a,a,pol)==const(2,pol)
        if b:assert mul(b,b,pol)==const(-3,pol) and add(a,b)==(Q(0),Q(1),Q(0),Q(0))
        h=const(1,pol) if tw==1 else a if tw==2 else b
        assert mul(h,h,pol)==const(tw,pol)
        pts=set();coeff=[tw*v for v in BASE]
        for x,y in P:
            X=add(const(x[0],pol),scale(x[1],a));Y=mul(h,add(const(y[0],pol),scale(y[1],a)),pol)
            assert mul(Y,Y,pol)==evaluate(coeff,X,pol)
            pts.add((X,Y))
        assert len(pts)==23
        den=lcm(*(v.denominator for x,y in pts for v in x))
        rows.append(dict(seed=seed,field_polynomial_ascending=pol,source_status='open',source_target=[3,2,1],source_active_characters=[-6,-3] if tw==-3 else [1,2],coefficients_ascending=coeff,points_at_infinity=1,total_projective=24,common_x_denominator_in_power_basis=den,affine_points=[dict(x=list(map(str,x)),y=list(map(str,y))) for x,y in sorted(pts)]))
        print('complete',seed,pol,'points',24,'x denominator',den)
    result=dict(source=SOURCE,source_completed=991,source_total=1248,additional_rows=len(rows),certified_total=991+len(rows),open_remaining=1248-991-len(rows),jacobian_torsion_reductions=pr,rank_upper_twists={'1':1,'2':1,'-3':0,'-6':0},rows=rows)
    json.dump(result,open('five_completed_rows.json','w'),indent=2)
    print('TRANSFER PASS; 996/1248')
if __name__=='__main__':main()
