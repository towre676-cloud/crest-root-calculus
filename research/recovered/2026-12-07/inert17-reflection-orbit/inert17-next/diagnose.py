from sieve_norm import *
from collections import Counter
L=Sieve(next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,1]));p=L.p
P=json.load(open('fast_contents_3_2_1_all.json'));P=[q for q in P for _ in range(2 if q['kind']=='split' else 1)];rhs=L.rhs(P);R={tuple(x%p**2 for x in r) for r in rhs}
# Use all depth-two discs from level-four survivors, sufficient for a lower bound on stable solutions.
data=json.load(open('sieve_3_2_1.json'));discs=sorted({(ch,L.red(v,p*p)) for ch,v in data['survivors']});counts=Counter();witnesses=[];known={'0','-1/2','-1/3','-1/5','-2/3','-2/7','-3/7','-3/8'}
for ch,v in discs:
    y=L.fun(v,ch);A=L.fun(L.add(v,(p*p,0)),ch);B=L.fun(L.add(v,(0,p*p)),ch)
    a=tuple((x-z)//(p*p)%p for x,z in zip(A,y));b=tuple((x-z)//(p*p)%p for x,z in zip(B,y));assert all((x-z)%(p*p)==0 for x,z in zip(A+B,y+y))
    det=(a[0]*b[1]-a[1]*b[0])%p
    if det:
        matching=[r for r in rhs if all((x-z)%(p*p)==0 for x,z in zip(y,r))]
        assert matching
        counts['isometric_discs']+=1;counts['permanent_solutions']+=len(matching)
        if len(witnesses)<10:witnesses.append(dict(chart=ch,centre=v,det=det,rhs=matching,columns=[a,b]))
    else:counts['singular_discs']+=1
print('discs',len(discs),counts,'witnesses',witnesses[:2])
# branch at v=s: exact central content and leading term conditions
s=L.s;centre=L.fun((s,0));matching=[r for r in rhs if all((x-z)%p**3==0 for x,z in zip(centre,r))];assert matching==[centre]
print('branch exact RHS exponents',rhs[centre])
w=(p,0);v=L.branch_v(w);leads=[L.mul(H,L.inv(N))[0]//p**2%p for N,H in L.images(v)];assert len(set(leads))==3 and all(x and pow(x,(p-1)//2,p)==1 for x in leads)
U,V=L.basis['basis'];a=U['height']//p*pow(U['log_over_p'],-2,p)%p;b=V['height']//p*pow(V['log_over_p'],-2,p)%p;assert all((a*x*x+b*y*y)%p for x,y in product(range(p),repeat=2) if x or y)
print('leading squares',leads,'quadratic mod p',a,b)
# shallow branch refine by finite differences rather than exhaustive function reevaluation
D=list(product(range(p),repeat=2));cur=[L.scale(p,w) for w in D if w!=L.zero];levels=[]
for k in range(2,6):
    step=p**(k-1);mod=p**k;Rk={tuple(x%mod for x in r) for r in rhs};left=[]
    if k==2:
        for w in cur:
            if tuple(x%mod for x in L.fun(L.branch_v(w))) in Rk:left.append(w)
    else:
        for w in cur:
            y=L.fun(L.branch_v(w));A=L.fun(L.branch_v(L.add(w,(step,0))));B=L.fun(L.branch_v(L.add(w,(0,step))));a1=tuple(x-z for x,z in zip(A,y));b1=tuple(x-z for x,z in zip(B,y));assert all(x%step==0 for x in a1+b1)
            for i,j in D:
                r=tuple((u+i*e+j*f)%mod for u,e,f in zip(y,a1,b1))
                if r in Rk:left.append(L.add(w,(i*step,j*step)))
    levels.append(len(left));cur=left;print('shallow branch level',k,len(left),flush=True)
json.dump(dict(key=[3,2,1],discs_from_level4=len(discs),counts=dict(counts),witnesses=witnesses,branch_central_rhs=centre,branch_leading_squares=leads,branch_form=[a,b],branch_shallow_counts=levels),open('diagnosis_3_2_1.json','w'),indent=2)
