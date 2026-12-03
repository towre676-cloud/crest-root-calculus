"""First numerator digits at every mod-11 disk. Exact Gaussian arithmetic modulo 11^3."""
import json
from itertools import product
from pathlib import Path
from collections import Counter
from gaussian import Z
from contents import images
from classes import sc,eval_forms,zero,one,digits

def triple(X,Y):
    a,b,c=-470,15552,373248
    h=4*a*c-b*b
    psi=3*X**4+4*a*X**3*Y+6*b*X**2*Y**2+12*c*X*Y**3+h*Y**4
    R=(2*X**6+4*a*X**5*Y+10*b*X**4*Y**2+40*c*X**3*Y**3+
       10*h*X**2*Y**4+(4*a*h-8*b*c)*X*Y**5+(2*b*h-16*c*c)*Y**6)
    F=X**3+a*X**2*Y+b*X*Y**2+c*Y**3
    return X*psi**2-4*F*R,Y*psi**2

def digit(n):
    n=n.mod(121)
    a=Z(1)
    for bit in bin(120)[2:]:
        a=(a*a).mod(121)
        if bit=='1':a=(a*n).mod(121)
    return ((1-a)/11).mod(11)

def form(a,b):
    return Z(4*a*a+10*b*b,a*b).mod(11)

squares={}
for a,b in product(range(11),repeat=2):
    r=(Z(8*a,7*b)**2).mod(11)
    assert squares.setdefault(r,form(a,b))==form(a,b)
assert len(squares)==61
def test(A,B):
    out=[]
    for N,H in images(A,B):
        n,h=triple(N.mod(1331),H.mod(1331))
        n=n.mod(1331)
        h=h.mod(1331)
        assert n.mod(11)!=Z(0) and h.mod(121)==Z(0)
        t2=((h/121)/n).mod(11)
        assert t2 in squares
        out.append((digit(n)-squares[t2]).mod(11))
    return tuple((out[0]-u).mod(11) for u in out[1:])

def corrections(data):
    result=[]
    for j in range(6):
        gs=[1,1,1]
        for q,place in data['data'].items():
            entries=place['classes'][j]
            assert len(entries)==1 and all(entries[0][1])
            weights=entries[0][0]
            if q=='5.1':
                assert weights==data['data']['5.0']['classes'][j][0][0]
                continue
            for i,w in enumerate(weights):
                if q=='2.0':
                    assert not w%2
                    w//=2
                gs[i]*=int(q.split('.')[0])**w
        result.append(gs)
    return result

def audit(data):
    gs=corrections(data)
    goals=[]
    for g in gs:
        goals.append(tuple((9*(digit(Z(g[0]))-digit(Z(e)))).mod(11) for e in g[1:]))
    classes=[]
    for j,path in enumerate(data['paths']):
        codes=[]
        for k in path:
            bit=0
            for i,z in enumerate(data['basis']):
                if k>>i&1:
                    from square_cover import p,v
                    q=p(z)
                    bit^=sc((int(q.polcoef(0)),int(q.polcoef(1))),(11,0))
            codes.append(bit)
        classes.append(codes)
    assert all(c==[0]*5 for c in classes)
    result=[]
    for pt in digits((11,0))+[None]:
        A,B=(pt,one) if pt is not None else (one,zero)
        ls=eval_forms(3,A,B)
        branch=any(a%11==b%11==0 for a,b in ls)
        if not branch and sum(sc(z,(11,0))//2 for z in ls)%2:continue
        rec=dict(v=pt,multiplicity=1 if branch else 2,compatible=False)
        result.append(rec)
        if not branch and len({sc(z,(11,0)) for z in ls})>1:continue
        rec['compatible']=True
        if branch:
            if pt!=(3,0):
                rec['transport']='v=3'
                continue
            Ns=[f for f,h in images(3,1)]
            table=[]
            for g in gs:
                offsets=tuple((digit(Z(Ns[0])/g[0])-digit(Z(n)/den)).mod(11) for n,den in zip(Ns[1:],g[1:]))
                if g==list(map(abs,Ns)):
                    table.append('equal exact contents')
                elif pt==(3,0):
                    if offsets==(Z(0),Z(0)):table.append('deeper check')
                    elif offsets[0] in squares.values() and offsets[1]==(-offsets[0]).mod(11):table.append('survives')
                    else:table.append('excluded at digit one')
                else:table.append('transport to v=3')
            rec['patterns']=table
        else:
            hits=[]
            for a,b in product(range(11),repeat=2):
                t=Z(a*11,b*11)
                U,V=(Z(*pt)+t,Z(1)) if pt is not None else (Z(1),t)
                pair=test(U,V)
                for j,goal in enumerate(goals):
                    if pair==goal:hits.append((a,b,j))
            rec['hits']=hits
    assert sum(row['multiplicity'] for row in result)==166
    return dict(contents=gs,disks=result)
if __name__=='__main__':
    import sys
    print(json.dumps(audit(json.load(open(sys.argv[1]))),indent=2))
