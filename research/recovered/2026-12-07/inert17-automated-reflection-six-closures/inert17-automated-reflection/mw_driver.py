#!/usr/bin/env python3
"""Synchronized prime-primary rank-one sieve, with automatically constructed models.
Unknown formal digits are wildcards. Bad reductions are skipped, never used as exclusions.
"""
from campaign import *
from systems import forms,local_hom
from mw_sieve import add,mul,formal_digit as old_digit,roots_mod,quotient_x,fx,primes
from basis_witnesses import times,card,mod,vp
from collections import Counter

def signclass(a,p=11):return min(a%p,(-a)%p)

def digit(E,x,y,p,n):
    """Division-polynomial evaluation on a unit-ordinate chart; exact mod p².
    Return None on an unhandled chart, which means no restriction."""
    M=p*p
    if y%p==0 or p<=3:return None
    a=-sum(E);b=sum(u*v for u,v in combinations(E,2));c=-prod(E)
    A=(b-a*a*pow(3,-1,M))%M;B=(c-a*b*pow(3,-1,M)+2*a**3*pow(27,-1,M))%M
    x=(x+a*pow(3,-1,M))%M;y%=M
    assert (y*y-x*x*x-A*x-B)%M==0
    iy=pow(2*y,-1,M)
    @lru_cache(None)
    def psi(m):
        if m==0:return 0
        if m==1:return 1
        if m==2:return 2*y%M
        if m==3:return (3*x**4+6*A*x*x+12*B*x-A*A)%M
        if m==4:return (4*y*(x**6+5*A*x**4+20*B*x**3-5*A*A*x*x-4*A*B*x-8*B*B-A**3))%M
        j=m//2
        if m%2:return (psi(j+2)*psi(j)**3-psi(j-1)*psi(j+1)**3)%M
        return psi(j)*iy*(psi(j+2)*psi(j-1)**2-psi(j-2)*psi(j+1)**2)%M
    v=psi(n);ph=(x*v*v-psi(n+1)*psi(n-1))%M;om=(psi(n+2)*psi(n-1)**2-psi(n-2)*psi(n+1)**2)*pow(4*y,-1,M)%M
    if v%p or not ph%p or not om%p:return None
    t=-ph*v*pow(om,-1,M)%M;assert t%p==0
    return t//p

def models(record):
    # Independently re-evaluate all rank and saturation prerequisites rather than trusting JSON flags.
    out=[]
    for m in record['models']:
        E=tuple(m['roots']);k=m['k'];rec=m['reciprocal']
        if bounds(E)['rank_upper']!=1 or len({e%11 for e in E})<3 or not m.get('point'):continue
        x,y=map(Q,m['point']);assert y*y==fx(E,x)
        n=card(E,11)
        if n%11==0:continue
        R=times((x,y),n,E)
        if R is None or vp(-R[0]/R[1],11)!=1:continue
        g=mod(-R[0]/R[1]/11,11)
        assert g
        if vp(x,11)>=0 and vp(y,11)>=0 and mod(y,11):
            z=digit(E,mod(x,121),mod(y,121),11,n);assert z==g,(E,z,g)
            if n in (8,12,16):assert old_digit(E,mod(x,121),mod(y,121),11,n)==z
        out.append((m['i'],E,k,rec,x,y,g,n))
    return out

def formal(M,ch,t,p=11):
    # Only unit ordinate and finite x charts; otherwise keep wildcard.
    vals={};details=[]
    for i,E,k,rec,x0,y0,g,n in M:
        try:
            if ch==1: x=k*(t*t if rec else pow(t*t,-1,p*p))%(p*p)
            else:x=k*(pow(t*t,-1,p*p) if rec else t*t)%(p*p)
        except ValueError:vals[i]=None;continue
        ys=[y for y in range(p*p) if (y*y-fx(E,x))%(p*p)==0]
        if not ys: # no root at p² excludes the whole disc for this integral chart
            return None,details
        ds=set()
        for y in ys:
            z=digit(E,x,y,p,n)
            if z is None:ds.add(None)
            else:
                if n in (8,12,16):assert old_digit(E,x,y,p,n)==z
                ds.add(signclass(z*pow(g,-1,p),p))
        vals[i]=None if None in ds else sorted(ds);details.append(dict(i=i,x=x,abs_classes=vals[i],h=n,basis_digit=g))
    return vals,details

def sieve_prime(record,M,targets,q,p=11):
    fs=forms(record['key'],record['scales'])
    if q<=2 or q==p or any(z.denominator%q==0 for f in fs for z in f):return None
    sq=roots_mod(q);dat=[]
    for i,E,k,rec,x,y,g,n0 in M:
        if len({e%q for e in E})<3 or k%q==0 or vp(x,q)<0 or vp(y,q)<0:continue
        n=card(E,q)
        if n%p:continue
        h=n
        while h%p==0:h//=p
        G=mul((mod(x,q),mod(y,q)),h,E,q)
        if G is None:continue
        logs={};R=None;a=0
        while R not in logs:logs[R]=a;R=add(R,G,E,q);a+=1
        assert R is None and a%p==0 and (n//h)%a==0
        dat.append((i,E,k,rec,h,logs,n,a))
    if not dat:return None
    adm=0;rows=[];matches=[[] for _ in targets]
    for t in [*range(q),None]:
        vals=[mod(a,q) if t is None else (mod(a,q)*t*t+mod(b,q))%q for a,b in fs]
        if any(z not in sq for z in vals):continue
        adm+=1;pat={}
        for i,E,k,rec,h,logs,n,a in dat:
            x=quotient_x(t,q,k,rec)
            if x is None:R=None
            else:
                z=fx(E,x)%q
                assert z in sq,(q,t,i,z)
                R=(x,sq[z])
            W=mul(R,h,E,q)
            if W not in logs:break
            pat[i]=signclass(logs[W],p)
        else:
            rows.append([t,pat]);
            for j,target in enumerate(targets):
                if target is not None and all(target.get(i) is None or x in target[i] for i,x in pat.items()):matches[j].append(t)
    return dict(prime=q,active=[i for i,*_ in dat],group_orders=[n for *_,n,a in dat],basis_orders=[a for *_,a in dat],admissible=adm,table=rows,matches=matches)

def run(record,discs,bound=5000):
    M=models(record);assert M
    f=[formal(M,ch,t) for ch,t in discs];targets=[v for v,d in f]
    known=Q(record['witnesses'][0]);kmod=mod(known,121)
    assert (0,kmod) in discs and (0,(-kmod)%121) in discs
    good={i for i,(ch,t) in enumerate(discs) if ch==0 and t in (kmod,(-kmod)%121)}
    assert all(targets[i] is not None and all(v==[1] or v is None for v in targets[i].values()) for i in good)
    remain={i for i in range(len(discs)) if targets[i] is not None};res=[];excluded={i:'formal' for i in range(len(discs)) if targets[i] is None}
    for q in primes(bound):
        r=sieve_prime(record,M,targets,q)
        if r is None:continue
        assert all(r['matches'][i] for i in good),(q,r,good)
        killed={i for i in remain if not r['matches'][i]}
        if killed:
            for i in killed:excluded[i]=q
            remain-=killed;print(record['key'],'prime',q,'active',r['active'],'excluded',[discs[i] for i in killed],flush=True)
        res.append(r)
        if remain<=good:break
    return dict(key=record['key'],discs=discs,formal=[dict(target=v,details=d) for v,d in f],certified_models=[i for i,*_ in M],known=sorted(good),excluded=excluded,remaining=sorted(remain),primes=res,closed=remain<=good)

if __name__=='__main__':
    records=[r for r in json.load(open('systems.json')) if r['status']=='locally_possible'];allout=[]
    for record in records:
        key=tuple(record['key'])
        from pathlib import Path
        path=Path('height_'+'_'.join(map(str,key))+'_both.json')
        if not path.exists():continue # transported or not yet height-isolated
        h=json.load(open(path)).get('reflection',[])
        if not h or any('height' not in x or x['height'].get('unresolved') or x['height'].get('branch_residues') for x in h):continue
        discs=sorted({(r['chart'],r['disc']) for x in h for r in x['height']['survivors']})
        if not discs or not record.get('witnesses'):continue
        r=run(record,discs);allout.append(r);print(key,'MW',r['closed'],'remaining',r['remaining'],flush=True)
    json.dump(allout,open('mw_results.json','w'),indent=2)
