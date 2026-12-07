from full_content import *
from collections import Counter

def data(key,idx):
    H=FullHeight(Campaign(*key));L=H.L;P=next(x for x in H.C.places if x.q==L.p)
    d=json.load(open('full_content_'+'_'.join(map(str,key))+'_'+str(idx)+'.json'))
    rhs=L.rhs(d['contents']);return H,L,P,d['path'],rhs

def run(key,idx):
    H,L,P,path,rhs=data(key,idx);p=L.p
    cur=[];branch=[]
    R={tuple(x%p**2 for x in r) for r in rhs}
    for ch,z0 in [(0,z) for z in P.digits]+[(1,P.zero)]:
        if not H.path_possible_full(P,path,ch,z0,1):continue
        F=L.red(L.F(z0,ch),p)
        if F==L.zero:branch.append((ch,z0));continue
        if F not in L.roots:continue
        for w in P.digits:
            z=P.add(z0,P.mul((p,0),w))
            if H.path_possible_full(P,path,ch,z,2) and tuple(x%p**2 for x in L.fun(z,ch)) in R:cur.append((ch,z))
    cc=Counter((ch,L.red(z,p)) for ch,z in cur);print(key,idx,'nonbranch',len(cur),sorted(cc.items()),'branch',branch,flush=True)
    # Branch centre and j>=2 test, then w/p modulo p. (Path test at v depth 2).
    B=[]
    for ch,z in branch:
        assert ch==0 and z[1]==0
        s=L.s; fs=L.forms();r=next(Q(-b,a) for a,b in fs if (a*z[0]+b)%p==0)
        v=(L.mp(r),0); y=L.fun(v,ch)
        deep=[t for t in rhs if all((a-b)%p**3==0 for a,b in zip(t,y))]
        # solve F(v)=w^2 mod p^6 using Newton; evaluate at w=p*residue
        vals=[]
        for w0 in P.digits:
            if w0==P.zero:continue
            w=L.scale(p,w0);u=v;t=L.mul(w,w)
            for _ in range(3):
                factors=[L.add(L.scale(a,u),(b,0)) for a,b in fs];df=L.zero
                for i,(a,b) in enumerate(fs):
                    g=(L.c*a,0)
                    for j,f in enumerate(factors):
                        if i!=j:g=L.mul(g,f)
                    df=L.add(df,g)
                u=L.sub(u,L.mul(L.sub(L.F(u),t),L.inv(df)))
            assert L.F(u)==t
            # Evaluate mod p^2, which depends on w/p mod p by the branch bounds.
            if tuple(x%p**2 for x in L.fun(u)) in R and H.path_possible_full(P,path,0,u,3):vals.append(w0)
        print('branch',str(r),'deep',len(deep),'shallow',len(vals),flush=True);B.append(dict(r=str(r),deep=deep,shallow=vals))
    return dict(key=key,idx=idx,nonbranch=cur,branches=B)
if __name__=='__main__':
    key=tuple(map(int,sys.argv[1:4]));idx=int(sys.argv[4]);r=run(key,idx);json.dump(r,open('screen2_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
