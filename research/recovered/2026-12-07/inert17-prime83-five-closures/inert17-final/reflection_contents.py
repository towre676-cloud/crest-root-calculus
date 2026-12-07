from real_cover import *
from sieve_norm import Sieve
from fast_content import FastPlace
from rank_screen import val
from fractions import Fraction as Q
from collections import Counter

def q_squares_possible(z,k,ch,q,sc=(2,14,14)):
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
            if len(known)==6 and reduce(xor,(u for i,u in known),0):continue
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

if __name__=='__main__':
    B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,1]);L=Sieve(B);p=L.p
    path=[34,35,96,98,3,0]
    P=[constrained_patterns(q,path,L) for q in [2,3,5]]
    P+=2*[j for j in json.load(open('fast_contents_3_2_1_all.json')) if j['q']==7]
    rhs=L.rhs(P);print('rhs',rhs,flush=True)
    data=json.load(open('reflection_3_2_1.json'));cur=[(ch,t) for ch,t in data['height'][0]['survivors'] if q_squares_possible(t,5,ch,p)]
    from reflection import f_ref
    cur=[(ch,t) for ch,t in cur if f_ref(L,t,ch) in rhs];print('survivors',len(cur),cur,flush=True)
    t0=pow(2,-1,p**5);print('exact t=+/-1/2',t0,(-t0)%p**5,'rhs',f_ref(L,pow(2,-1,L.M),0),flush=True)
    # derivative mod p for each survivor at t=+/- 1/2 and step p^2 (actual f)
    for t in [pow(2,-1,L.M),(-pow(2,-1,L.M))%L.M]:
        y=f_ref(L,t,0);v=f_ref(L,(t+p**2)%L.M,0);print('derivative',t,[(b-a)//p**2%p for a,b in zip(y,v)],flush=True)
    json.dump(dict(patterns=P,rhs=[list(r) for r in rhs],survivors=cur),open('reflection_contents_3_2_1.json','w'),indent=2)
