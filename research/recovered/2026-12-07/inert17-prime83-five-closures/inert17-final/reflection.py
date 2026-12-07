from real_cover import *
from sieve_norm import Sieve
from basis_witnesses import logu
from itertools import product

# sigma v=1-v, v=(1+t sqrt(2))/2; t=m/n in Q.
# On primitive rational charts evaluate the six forms at (A:B)=(m sqrt(2)+n:2n).
# The common scalar is irrelevant to the ratio squareclasses.

def check_reflection(path,q,maxdepth=6):
    P=Loc(q);places=[P]+([Loc(q,1)] if P.kind=='split' else [])
    stack=[(0,0,0),(1,0,1)];survive=[];nodes=0
    while stack:
        ch,z,k=stack.pop();nodes+=1;possible=True;unknown=False
        for L in places:
            coeff=[(L.embed((0,a)),L.embed((a+2*b,0))) for a,b in FORMS]
            if ch:coeff=[(b,a) for a,b in coeff]
            vals=[L.add(L.mul(a,(z,0)),b) for a,b in coeff]
            known=[]
            for j,(v,(a,b)) in enumerate(zip(vals,coeff)):
                if L.v(v)+L.prec<=k*L.e+L.v(a):known.append((j,L.code(v)))
                else:unknown=True
            if known:
                base,cl=known[0]
                if any(code^cl!=L.codes[path[j]^path[base]] for j,code in known):possible=False;break
            if len(known)==6 and reduce(xor,(code for j,code in known),0):possible=False;break
        if not possible:continue
        if not unknown or k>=maxdepth:survive.append((ch,z,k));continue
        stack.extend((ch,z+q**k*i,k+1) for i in range(q))
    return len(survive),nodes,survive

def f_ref(L,t,ch):
    # t finite/integral: v=(1+t sqrt(2))/2.
    if ch==0:return L.fun(L.scale(pow(2,-1,L.M),(1,t)),0)
    # t^{-1} in pZp: use v^{-1}=2t^{-1}/(t^{-1}+sqrt(2)).
    return L.fun(L.mul((2*t,0),L.inv((t,1))),1)

def run():
    D=json.load(open('trace_3_2_1.json'));pathrows=[j['path'] for j in D if j['status']=='open' and j['common']==[[1,-1,0,-1]]];assert len(pathrows)==2
    screen=[]
    for path in pathrows:
        rows=[]
        for q in [2,3,5,7,11,13,17,19,23,31,41,47]:
            n,nodes,surv=check_reflection(path,q);rows.append([q,n,nodes]);print(path,q,n,nodes,flush=True)
            if not n:break
        screen.append(dict(path=path,rows=rows))
    # For the trace-one line restrict the norm-content upper set at inert/ramified bad places.
    B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,1]);L=Sieve(B);p=L.p
    P=json.load(open('fast_contents_3_2_1_all.json'));P=[dict(j,patterns=[a for a in j['patterns'] if a[1]==a[2]]) for j in P];P=[q for q in P for _ in range(2 if q['kind']=='split' else 1)]
    rhs=L.rhs(P);assert all(a==b for a,b in rhs);print('reflection RHS',rhs,flush=True)
    # Path conditions at p=11 are stable away from branch residues.
    allres=[]
    for path in pathrows:
        n,nodes,surv=check_reflection(path,p);print('11 classes',surv,flush=True)
        # all rational chart lifts to p^k. Check squareclass path using same exact local cover cells.
        def allowed(ch,t,k):return any(ch==cc and (t-z)%p**min(k,kk)==0 for cc,z,kk in surv)
        cur=[(0,t) for t in range(p) if allowed(0,t,1)]+([(1,0)] if allowed(1,0,1) else [])
        counts=[]
        for k in range(2,6):
            M=p**k;step=p**(k-1);R={tuple(x%M for x in r) for r in rhs};left=[]
            for ch,z in cur:
                for i in range(p):
                    t=z+i*step
                    if not allowed(ch,t,k):continue
                    v=L.scale(pow(2,-1,L.M),(1,t)) if ch==0 else L.mul((2*t,0),L.inv((t,1)))
                    f=L.red(L.F(v,ch),p)
                    # branch residues cannot be on trace-one line at this p except rational reflection fixed roots, checked separately
                    assert f!=L.zero,(ch,t,v)
                    if f not in L.roots:continue
                    y=f_ref(L,t,ch)
                    if tuple(a%M for a in y) in R:left.append((ch,t))
            counts.append(len(left));cur=left;print('trace height',path,k,len(left),flush=True)
        allres.append(dict(path=path,counts=counts,survivors=cur))
    json.dump(dict(screen=screen,rhs=[list(r) for r in rhs],height=allres),open('reflection_3_2_1.json','w'),indent=2)
if __name__=='__main__':run()
