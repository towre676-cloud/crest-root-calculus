"""Certify index one of the three-point subgroup using an explicit uniform height gap."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial, prod
from cypari2 import Pari
import json,sys

here=Path(__file__).resolve().parent
if len(sys.argv)>1:
    d=Path(sys.argv[1]);files=[d/'selmer_quadrics.json',d/'mask2-point.json',d/'mask4-point.json',d/'odd-saturation.json']
else:
    files=[here.parent/'continuation-selmer/receipts/w-two-quadrics.json',here/'mask2-point.json',here.parent/'rank-next-selmer/mask4-point.json',here/'odd-saturation.json']
old,m2,m4,sat=[json.loads(f.read_text()) for f in files]
p=Pari();p.allocatemem(400_000_000,silent=True)
p('fy='+old['field']+';F=nfinit(fy);one=Mod(1,fy);cc=one*['+','.join(old['cubic_coefficients'])+'];E=ellinit([0,cc[1],0,cc[2],cc[3]],F);')
p('yy=Mod(y,fy);ii=-(yy^5-10*yy^3+4*yy+1)/(5*yy^4-10*yy^2);tt=yy+ii;bb=(ii-tt)*(4*ii^3+3*tt*ii^2+2*tt^2*ii+tt^3);ce=(ii-tt)*(6*ii^2+3*tt*ii+tt^2);dd=(ii-tt)*(4*ii+tt);gx=-ce+bb^2/4;gy=-dd+bb*ce/2-bb^3/8;G=[gx,gy];')
p('P2=one*['+','.join(m2['old_weierstrass'])+'];P4=one*['+','.join([m4['x'],m4['y']])+'];PP=[G,P2,P4];')
assert p('tt^5-tt+1==0 && ii^2==-1 && vecmin(apply(P->ellisoncurve(E,P),PP))')
assert p('F.sign==[0,5] && vecmax(apply(z->denominator(nfalgtobasis(F,z)),cc))==1')
disc=int(abs(p('nfeltnorm(F,E.disc)')))
assert disc==2**40*19**6*151**6
local={}
for prime in (2,19,151):
    expected=[list(map(int,z)) for z in p(f'apply(v->my(w=elllocalred(E,v));[v.e,v.f,nfeltval(F,E.disc,v),w[2],w[4],nfeltval(F,w[3][1],v)],idealprimedec(F,{prime}))')]
    assert all(row[-2:]==[1,0] for row in expected)
    local[prime]=expected
p('J=minpoly(E.j);coeff=Vec(subst(J,x,2000*x+2000));')
assert p('sum(k=2,#coeff,abs(coeff[k]))<abs(coeff[1])') # |j-2000|<2000
# Uniform nome bounds. E4(q)=1+240 sum n^3 q^n/(1-q^n); Delta(q)=q prod(1-q^n)^24.
r=Q(1,5000)
e4err=240*r*(1+4*r+r*r)/(1-r)**5
assert e4err<Q(1,20)
assert (1-e4err)**3*(1-24*r/(1-r))/r>4000 # exp(-u) >= 1-u
def exp_lower(x):return sum(x**n/factorial(n) for n in range(41))
assert exp_lower(Q(314,100)*Q(173,100))>225 # pi>3.14, sqrt(3)>1.73
assert exp_lower(Q(213,25))>5000
# Since s>=pi sqrt(3)>27/5, s<=log(5000)<213/25,
# the normalized elliptic local height (Silverman convention) exceeds each interval bound.
lower=[]
for k in range(10):
    a=Q(k,20);b=a+Q(1,20)
    B=b*b-b+Q(1,6)
    z=1/sum((Q(27,5)*a)**j/factorial(j) for j in range(10))
    log_upper=sum((-1)**(j-1)*z**j/j for j in range(1,10))
    lo=(Q(27,5) if B>=0 else Q(213,25))*B/2-log_upper-Q(1,14)
    assert lo>-Q(53,100)
    lower.append(float(lo))
# Use 2*atanh for elementary logarithm lower bounds.
def log_lower(n):
    x=Q(n-1,n+1)
    return 2*sum(x**(2*j+1)/(2*j+1) for j in range(175))
assert log_lower(2)>Q(69,100) and log_lower(19)>Q(294,100) and log_lower(151)>5
height_lower=Q(19,10)
assert (40*Q(69,100)+6*Q(294,100)+30)/6-20*Q(53,100)>height_lower
# Every archimedean embedding has |y|=|t-i|<3, since t^5=t-1 and |t|>=2 is impossible.
p('cBound=vecmax(apply(z->sum(k=0,poldegree(lift(z)),abs(polcoef(lift(z),k))*3^k),cc))')
M=Q(str(p('cBound'))); assert M<10**9
dup=max(1+10*M+5*M*M,4+12*M)
# Relative height upper bound h_F(x(2P)) <= 4 h_F(x(P))+ C, with C<500.
assert dup<2**70 and 10*70*Q(7,10)<500 and exp_lower(Q(7,10))>2
diagonal=[]
for idx,cap in enumerate([33,45,32],1):
    p(f'Xa=ellmul(E,PP[{idx}],8)[1];mf=minpoly(Xa);mf=mf/content(mf);')
    assert p('denominator(mf)==1 && content(mf)==1')
    degree=int(p('poldegree(mf)')); sq=int(p('Vec(mf)*Col(Vec(mf))'))
    assert sq>0 and 10%degree==0
    hh=Q(10,degree)*Q(sq.bit_length(),2)*Q(7,10) # Landau: Mahler measure <= Euclidean coefficient norm
    assert (hh+Q(500,3))/64<cap
    diagonal.append(cap)
# If I is index, Hermite's three-dimensional inequality gives I² <=2*Reg(subgroup)/height_lower³.
assert 2*prod(diagonal)/height_lower**3<120**2
# Independently recheck degree-one finite-group character values for all primes through 119.
p('ev(z)=subst(lift(z),y,rr)')
checked=[]
for ell in map(int,p.primes([3,119])):
    rows=sat['ell_to_rows'][str(ell)];assert len(rows)==3
    for q,y,N,v in rows:
        assert p(f'isprime({q}) && subst(fy,y,Mod({y},{q}))==0')
        p(f'rr=Mod({y},{q});cr=apply(ev,cc);Er=ellinit([0,cr[1],0,cr[2],cr[3]],rr);'
          'RP=apply(P->apply(ev,P),PP);')
        assert p(f'Er.disc!=0 && ellcard(Er)=={N} && {N}%{ell}==0')
        p(f'fr=apply(P->ellmul(Er,P,{N//ell}),RP);')
        anchor=next(j for j,a in enumerate(v,1) if a)
        assert v[anchor-1]==1 and p(f'fr[{anchor}]!=[0] && ellmul(Er,fr[{anchor}],{ell})==[0]')
        assert all(p(f'ellmul(Er,fr[{anchor}],{a})==fr[{k}]') for k,a in enumerate(v,1))
    rr=';'.join(','.join(map(str,row[-1])) for row in rows)
    assert p(f'matdet(Mod(1,{ell})*[{rr}])!=0')
    checked.append(ell)
print(json.dumps(dict(relative_canonical_height_strict_lower=str(height_lower),arch_interval_lower_bounds=lower,
      finite_local_rows=local,relative_height_diagonal_strict_upper=diagonal,strict_index_upper=120,
      certified_odd_saturation_primes=checked,index_after_separate_two_independence_check=1),indent=2))
