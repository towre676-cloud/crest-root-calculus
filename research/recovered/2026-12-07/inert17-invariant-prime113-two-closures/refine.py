from screen2 import *

def refine(key,idx):
 H,L,P,path,rhs=data(key,idx);p=L.p
 r=json.load(open('screen2_'+'_'.join(map(str,key))+'_'+str(idx)+'.json'));cur=[(ch,tuple(z)) for ch,z in r['nonbranch']];counts=[len(cur)]; stages={2:cur}
 for k in range(3,6):
  step=p**(k-1);mod=p**k;R={tuple(x%mod for x in rr) for rr in rhs};left=[]
  for ch,z in cur:
   y=L.fun(z,ch);a=tuple(i-j for i,j in zip(L.fun(L.add(z,(step,0)),ch),y));b=tuple(i-j for i,j in zip(L.fun(L.add(z,(0,step)),ch),y));assert all(x%step==0 for x in a+b)
   for i,j in P.digits:
    u=L.add(z,(i*step,j*step))
    if tuple((v+i*x+j*w)%mod for v,x,w in zip(y,a,b)) in R and H.path_possible_full(P,path,ch,u,k):left.append((ch,u))
  cur=left;counts.append(len(cur));stages[k]=cur
  print(key,idx,k,len(cur),'rational b=0 mod p^(k-1)',sum(z[1]%step==0 for ch,z in cur),'base discs',len(set((ch,L.red(z,p**2)) for ch,z in cur)),flush=True)
 records=[]
 for ch,z in sorted(set((ch,L.red(z,p**2)) for ch,z in cur)):
  w=L.fun(z,ch);a=tuple((i-j)//(p*p)%p for i,j in zip(L.fun(L.add(z,(p*p,0)),ch),w));b=tuple((i-j)//(p*p)%p for i,j in zip(L.fun(L.add(z,(0,p*p)),ch),w));det=(a[0]*b[1]-a[1]*b[0])%p
  exact=sum(len(v) for rr,v in rhs.items() if all((i-j)%p**2==0 for i,j in zip(rr,w)))
  rr=[rr for rr in rhs if all((i-j)%p**2==0 for i,j in zip(rr,w))]
  records.append(dict(ch=ch,z=z,columns=[a,b],det=det,rhs=exact,rhs_values=rr))
  print('disc',ch,z,'D',a,b,'det',det,'RHS',exact,flush=True)
 return dict(key=key,idx=idx,counts=counts,stages=stages,discs=records)
if __name__=='__main__':
 key=tuple(map(int,sys.argv[1:4]));idx=int(sys.argv[4]);r=refine(key,idx);json.dump(r,open('refine_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
