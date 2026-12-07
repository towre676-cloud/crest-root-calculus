from real_cover import *
from sieve_norm import Sieve
from fast_content import FastPlace
from rank_screen import val
from fractions import Fraction as Q
from collections import Counter

def q_squares_possible(z,k,ch,q,sc=(7,1,-14)):
    m,n=(z,1) if ch==0 else (1,z)
    for v,h in zip((25*n*n-2*m*m,18*m*m-n*n,4*n*n-2*m*m),sc):
        if not v:continue
        a,u=val(v,q);b,w=val(h,q);prec=3 if q==2 else 1
        if a+prec>k:continue
        if (a-b)%2:return False
        x=u*pow(w,-1,q**prec)%q**prec
        if (x!=1 if q==2 else pow(x,(q-1)//2,q)!=1):return False
    return True

def constrained_patterns(q,path,L,depth=12):
    P=Loc(q);assert P.kind!='split';F=FastPlace(q,2);F.primitive_on_smooth(L)
    stack=[(0,0,0),(1,0,1)];out=set();nodes=0;mx=0
    while stack:
        ch,z,k=stack.pop();nodes+=1;mx=max(mx,k)
        if not q_squares_possible(z,k,ch,q):continue
        if k:
            t=P.ball((z,0),k*P.e);one=P.const(1,k*P.e+32);rt=P.ball((0,1),k*P.e+32)
            if ch==0:A,Z=P.ba(one,P.bm(rt,t)),P.bc(2,one)
            else:A,Z=P.ba(t,rt),P.bc(2,t)
            vals=[P.ba(P.bc(a,A),P.bc(b,Z)) for a,b in FORMS];known=[]
            for i,(v,n) in enumerate(vals):
                if P.v(v)+P.prec<=n:known.append((i,P.code(v)))
            if known:
                a,h=known[0]
                if any(h^u!=P.codes[path[a]^path[i]] for i,u in known):continue
            if len(known)==6 and reduce(xor,(u for i,u in known),0)!=P.codes[1]:continue
            u=P.norm_pair(A,Z)
            if u is not None:
                A,Z,_=u;vv=[]
                for _ in range(3):
                    j=F.projection(A,Z,L.D,L.KN,L.E)
                    if j is None:break
                    vv.append(j);A,Z=Z,P.bs(Z,A)
                if len(vv)==3:
                    assert vv[1]==vv[2],(q,ch,z,k,vv)
                    out.add(tuple(vv));continue
        assert k<depth,(q,k,z)
        stack.extend((ch,z+q**k*i,k+1) for i in range(q))
    print('constrained content',q,len(out),nodes,mx,sorted(out),flush=True)
    return dict(q=q,e=P.e,f=P.f,kind=P.kind,nodes=nodes,depth=mx,patterns=sorted(out))


def split_content(q,path,L,which):
    # At split place use integral embedding of sqrt2 with certified precision.
    P=Loc(q,which);F=FastPlace(q,2);F.primitive_on_smooth(L);assert P.kind=='split'
    stack=[(0,0,0),(1,0,1)];out=set();nodes=0;mx=0
    while stack:
        ch,z,k=stack.pop();nodes+=1;mx=max(mx,k)
        if not q_squares_possible(z,k,ch,q):continue
        if k:
            t=P.ball((z,0),k);one=P.const(1,k+32);rt=P.ball((P.rt,0),min(k+32,10))
            if ch==0:A,Z=P.ba(one,P.bm(rt,t)),P.bc(2,one)
            else:A,Z=P.ba(t,rt),P.bc(2,t)
            vals=[P.ba(P.bc(a,A),P.bc(b,Z)) for a,b in FORMS];known=[]
            for i,(v,n) in enumerate(vals):
                if P.v(v)+P.prec<=n:known.append((i,P.code(v)))
            if known:
                a,h=known[0]
                if any(h^u!=P.codes[path[a]^path[i]] for i,u in known):continue
            if len(known)==6 and reduce(xor,(u for i,u in known),0)!=P.codes[1]:continue
            u=P.norm_pair(A,Z)
            if u is not None:
                A,Z,_=u;vv=[]
                for _ in range(3):
                    j=F.projection(A,Z,L.D,L.KN,L.E)
                    if j is None:break
                    vv.append(j);A,Z=Z,P.bs(Z,A)
                if len(vv)==3:out.add(tuple(vv));continue
        assert k<9,(q,k,z)
        stack.extend((ch,z+q**k*i,k+1) for i in range(q))
    print('split content',q,which,len(out),nodes,mx,sorted(out),flush=True)
    return dict(q=q,e=P.e,f=P.f,kind=P.kind,nodes=nodes,depth=mx,patterns=sorted(out))
if __name__=='__main__':
    from reflection import f_ref
    B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,-2]);L=Sieve(B);p=L.p
    data=json.load(open('twist_cover.json'))['paths'];paths=[j['path'] for j in data if j['status']=='open' and j['common']==[[1,-1,0,-1]]];assert len(paths)==2
    out=[]
    for path in paths:
        P=[constrained_patterns(q,path,L,depth=20) for q in [2,3,5]]+[split_content(7,path,L,i) for i in range(2)]
        rhs=L.rhs(P);print('rhs',len(rhs),sorted(rhs),flush=True)
        # Evaluate ALL nonbranch rational reflection t-parameters with the two charts and necessary square conditions.
        cur=[(0,i) for i in range(p)]+[(1,0)]
        counts=[]
        for k in range(2,6):
            M=p**k;step=p**(k-1);R={tuple(r%M for r in v) for v in rhs};nxt=[]
            for ch,z in cur:
                for i in range(p):
                    t=z+i*step
                    if not q_squares_possible(t,k,ch,p):continue
                    v=L.scale(pow(2,-1,L.M),(1,t)) if ch==0 else L.mul((2*t,0),L.inv((t,1)))
                    if L.red(L.F(v,ch),p)==L.zero:raise RuntimeError('branch residue',t,ch)
                    if L.red(L.F(v,ch),p) not in L.roots:continue
                    # handle v at infinity using correct chart (at p inert and t integral v is integral; at t inverse divisible by p reciprocal chart)
                    if tuple(r%M for r in f_ref(L,t,ch)) in R:nxt.append((ch,t))
            cur=nxt;counts.append(len(cur));print('reflection',path,k,len(cur),cur[:20],flush=True)
        deriv=[]
        for ch,t in cur:
            y=f_ref(L,t,ch);diff=tuple(a-b for a,b in zip(f_ref(L,t+p*p,ch),y));assert all(x%(p*p)==0 for x in diff)
            deriv.append([ch,t,t%(p*p),[x//(p*p)%p for x in diff],sum(tuple(r%(p*p) for r in v)==tuple(r%(p*p) for r in y) for v in rhs)])
        print('derivatives',deriv,flush=True)
        out.append(dict(path=path,contents=P,rhs=sorted(rhs),counts=counts,survivors=cur,derivatives=deriv))
    json.dump(out,open('twist_reflection_height.json','w'),indent=2)
