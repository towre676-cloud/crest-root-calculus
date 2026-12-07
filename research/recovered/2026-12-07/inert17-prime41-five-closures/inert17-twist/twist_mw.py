from mw_sieve import add,mul,formal_digit,signclass,primes,roots_mod,quotient_x,fx
from basis_witnesses import card,times,mod,vp
from fractions import Fraction as Q
from math import prod
import json
M=json.load(open('twist_models.json'));MODELS=[(tuple(r['E']),r['k'],Q(r['X']),Q(r['Y']),r['recip']) for r in M];assert all(r['rank_upper']==1 and r['formal_v']==1 for r in M)
def square_forms(t,p):
    z=pow(7,-1,p)
    if t is None:return (1,-2*z%p,18%p,z)
    u=t*t%p;return (u,(25-2*u)*z%p,(18*u-1)%p,(u-2)*z%p)
def formal_constraints(t):
    p=11;M=p*p;out=[];details=[]
    for E,k,x0,y0,recip in MODELS:
        x=k*(pow(t*t,-1,M) if recip else t*t)%M
        y=next(y for y in range(M) if (y*y-fx(E,x))%M==0)
        n=card(E,p);a=formal_digit(E,x,y,p,n);b=formal_digit(E,mod(x0,M),mod(y0,M),p,n)
        assert b
        X,Y=times((x0,y0),n,E);assert b==mod((-X/Y)/p,p)
        out.append(signclass(a*pow(b,-1,p)))
        details.append(dict(roots=E,n=n,x=x,y=y,digit=a,basis_digit=b,absolute_multiple=out[-1]))
    return out,details

def sieve_prime(q,targets):
    sq=roots_mod(q);data=[]
    for i,(E,k,x,y,recip) in enumerate(MODELS):
        n=card(E,q)
        if n%11:continue
        h=n;ell=1
        while h%11==0:h//=11;ell*=11
        G=mul((mod(x,q),mod(y,q)),h,E,q)
        if G is None:continue
        logs={};R=None;a=0
        while R not in logs:
            logs[R]=a;R=add(R,G,E,q);a+=1
        assert R is None and a%11==0 and ell%a==0
        data.append((i,E,k,recip,h,logs,a,n))
    if not data:return None
    counts=[0]*len(targets);admissible=0;patterns=set();matching=[[] for _ in targets];table=[]
    for t in [*range(q),None]:
        if any(x%q not in sq for x in square_forms(t,q)):continue
        admissible+=1;pattern=[]
        for i,E,k,recip,h,logs,a,n in data:
            x=quotient_x(t,q,k,recip)
            R=None if x is None else (x,sq[fx(E,x)%q])
            W=mul(R,h,E,q)
            if W not in logs:break
            pattern.append(signclass(logs[W]))
        else:
            patterns.add(tuple(pattern));table.append([t,pattern])
            for j,target in enumerate(targets):
                if all(c==target[i] for c,(i,*_) in zip(pattern,data)):
                    counts[j]+=1;matching[j].append(t)
    return dict(prime=q,active=[i for i,*_ in data],group_orders=[n for *_,n in data],basis_orders=[a for *_,a,n in data],admissible_t=admissible,patterns=len(patterns),matches=counts,matching=matching,table=table)
if __name__=='__main__':
    a,da=formal_constraints(20);b,db=formal_constraints(101);c,dc=formal_constraints(42);d,dd=formal_constraints(79)
    assert a==b and c==d and c==[1]*5
    print('open',a,'known',c,flush=True)
    rows=[]
    for q in primes(5000):
        if q in (2,3,5,7,11):continue
        assert all(len({e%q for e in E})==3 for E,*_ in MODELS)
        r=sieve_prime(q,[a,c]);
        if not r:continue
        assert r['matches'][1]>0
        rows.append(r)
        if len(r['active'])>=2:print(q,r['active'],r['matches'],flush=True)
        if r['matches'][0]==0:
            print('EXCLUDED',r,flush=True);break
    json.dump(dict(open=a,known=c,formal=[da,db,dc,dd],primes=rows),open('twist_mw.json','w'),indent=2)
