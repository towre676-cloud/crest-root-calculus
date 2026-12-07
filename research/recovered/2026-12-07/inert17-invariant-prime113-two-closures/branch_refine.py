"""Exact shallow branch sieve in w rather than the singular coordinate v."""
from screen2 import *

def lift_v(L,r,w):
    fs=L.forms();v=(L.mp(r),0);t=L.mul(w,w)
    for _ in range(3):
        factors=[L.add(L.scale(a,v),(b,0)) for a,b in fs];df=L.zero
        for i,(a,b) in enumerate(fs):
            g=(L.c*a,0)
            for j,f in enumerate(factors):
                if i!=j:g=L.mul(g,f)
            df=L.add(df,g)
        v=L.sub(v,L.mul(L.sub(L.F(v),t),L.inv(df)))
    assert L.F(v)==t
    return v

def run(key,idx):
 H,L,P,path,rhs=data(key,idx);p=L.p;out=[]
 r=json.load(open('screen2_'+'_'.join(map(str,key))+'_'+str(idx)+'.json'))
 for row in r['branches']:
  assert not row['deep'] # deep branch excludes by height mod p^3
  a=Q(row['r']);cur=[L.scale(p,tuple(w)) for w in row['shallow']];counts=[len(cur)]
  # w in pO, so precision p^k suffices to know the height mod p^k.
  # Initial w values modulo p^2, lift modulo p^3 explicitly.
  for k in range(3,5):
   if not cur:break
   R={tuple(x%p**k for x in rr) for rr in rhs};left=[];step=p**(k-1)
   for w in cur:
    for u in P.digits:
     W=L.add(w,L.scale(step,u));v=lift_v(L,a,W)
     if H.path_possible_full(P,path,0,v,k+1) and tuple(x%p**k for x in L.fun(v)) in R:left.append(W)
   cur=left;counts.append(len(cur));print(key,a,k,len(cur),flush=True)
   if len(cur)>2000:break
  out.append(dict(root=str(a),counts=counts,ordinates=cur,abscissae=[lift_v(L,a,w) for w in cur]))
 return out
if __name__=='__main__':
 key=tuple(map(int,sys.argv[1:4]));idx=int(sys.argv[4]);r=run(key,idx);json.dump(r,open('branch_refine_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
