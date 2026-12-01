"""Verify three independent rational elliptic points and all eight Selmer representatives.

Uses only Python's standard library and arithmetic in Q(i)[t]/(t^5 - t + 1).
The unconditional upper bound dim Sel_2 <= 3 is the prior project's separate certificate.
"""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
ZERO=(0,)*10
ONE=(1,)+(0,)*9

def read(name):
    return json.loads((HERE/name).read_text())

def require(ok,why):
    if not ok:
        raise ValueError(why)

def elt(d):
    a=tuple(Fraction(n,d['denominator']) for n in d['coefficients'])
    require(len(a)==10,"coefficient count")
    return a

def add(*args):
    return tuple(map(sum,zip(*args)))

def neg(a):
    return tuple(-x for x in a)

def sub(a,b):
    return add(a,neg(b))

def mul(a,b):
    tmp=[[0]*9,[0]*9]
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            idx=j%5+k%5
            deg=j//5+k//5
            tmp[deg%2][idx]+=x*y*(-1 if deg==2 else 1)
    for row in tmp:
        for j in range(8,4,-1):
            row[j-4]+=row[j]
            row[j-5]-=row[j]
    return tuple(tmp[0][:5]+tmp[1][:5])

def curve(x,c):
    return add(mul(x,add(mul(x,add(x,c[0])),c[1])),c[2])

def cmul(u,v,c):
    tmp=[ZERO]*5
    for j,x in enumerate(u):
        for k,y in enumerate(v):
            tmp[j+k]=add(tmp[j+k],mul(x,y))
    for j in (4,3):
        for k in range(3):
            tmp[j-1-k]=sub(tmp[j-1-k],mul(tmp[j],c[k]))
    return tmp[:3]

def det3(cols):
    def tr(i,j,k):
        return mul(cols[0][i],mul(cols[1][j],cols[2][k]))
    return sub(add(tr(0,1,2),tr(1,2,0),tr(2,0,1)),add(tr(0,2,1),tr(2,1,0),tr(1,0,2)))

def evaluate(a,p,i,t):
    value=sum(x.numerator*pow(x.denominator,-1,p)*t**(j%5)*i**(j//5) for j,x in enumerate(a))
    return value%p

def reduction(row,c):
    p,i,t=row['p'],row['i'],row['t']
    require(p>=3 and all(p%d for d in range(2,int(p**.5)+1)), "residue prime")
    require((i*i+1)%p==0 and (t**5-t+1)%p==0 and (5*t**4-1)%p, "unramified specialization of F")
    co=[evaluate(a,p,i,t) for a in c]
    return p,co

def main():
    data=read('rank-three.json')
    representatives=read('all-selmer-classes.json')
    c=[elt(a) for a in data['curve_coefficients']]
    pts=[tuple(elt(a) for a in q) for q in data['points']]
    require(len(pts)==3 and all(mul(y,y)==curve(x,c) for x,y in pts),"three points on E")
    row=data['no_rational_two_torsion']
    p,coeff=reduction(row,c)
    a,b,d=coeff
    require(row['cubic_coefficients']==coeff and all((u**3+a*u**2+b*u+d)%p for u in range(p)),"irreducible cubic reduction")

    signs=[]
    for row in data['characters']:
        p,co=reduction(row,c)
        a,b,d=co
        r=row['eta']
        require((r**3+a*r**2+b*r+d)%p==0 and (3*r**2+2*a*r+b)%p,"simple cubic root")
        residues=[(evaluate(X,p,row['i'],row['t'])-r)%p for X,Y in pts]
        signs0=[pow(z,(p-1)//2,p) for z in residues]
        require(all(v in (1,p-1) for v in signs0),"undefined legendre class")
        observed=[1 if v==1 else -1 for v in signs0]
        require(observed==row['legendre'],"point class character")
        signs.append([s<0 for s in observed])
    kernel=[v for v in product((0,1),repeat=3) if all(sum(a*b for a,b in zip(v,row))%2==0 for row in signs)]
    require(kernel==[(0,0,0)],"independent classes")
    require(len(representatives)==8 and [e['mask'] for e in representatives]==list(range(8)) and representatives[0]['point']=='infinity',"mask list")
    allpts={j:tuple(elt(v) for v in representatives[j]['point']) for j in range(1,8)}
    for j in range(1,8):
        X,Y=allpts[j]
        require(mul(Y,Y)==curve(X,c),"subset point")
        bit=j&-j
        q=pts[bit.bit_length()-1]
        if j==bit:
            require((X,Y)==q,"singleton representative")
            continue
        x1,y1=q
        x2,y2=allpts[j^bit]
        dx,dy=sub(x2,x1),sub(y2,y1)
        require(dx!=ZERO and mul(mul(dx,dx),add(X,x1,x2,c[0]))==mul(dy,dy) and
                mul(dx,add(Y,y1))==mul(dy,sub(x1,X)),"rational group law")
    for cert in data['cubic_representatives']:
        m=cert['mask']
        X,Y=allpts[m]
        rec=representatives[m]['projective_preimage']
        z=[elt(x) for x in rec['coordinates']]
        delta=[elt(x) for x in cert['delta']]
        require(rec['W']==1 and cmul(delta,cmul(z,z,c),c)==[X,neg(ONE),ZERO],"archived mask cubic-square identity")
        basis=[[ONE,ZERO,ZERO],[ZERO,ONE,ZERO],[ZERO,ZERO,ONE]]
        n=det3([cmul(z,e,c) for e in basis])
        require(mul(elt(cert['norm_root']),n)==Y,"signed projected ordinate")
    print(json.dumps({
        'on_curve':len(pts),'local_characters':[r['legendre'] for r in data['characters']],
        'E_has_no_nonzero_rational_2_torsion':True,'rank_lower_bound':3,
        'verified_global_elliptic_classes':list(range(8)),
        'verified_global_points_on_archived_quadrics':[d['mask'] for d in data['cubic_representatives']]
    },indent=2))

if __name__=='__main__':
    main()
