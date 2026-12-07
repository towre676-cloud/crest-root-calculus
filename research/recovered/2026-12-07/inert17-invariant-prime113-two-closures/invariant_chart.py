"""Desingularize rational residue discs by (X,B)=((a-r)/p,(b/p)^2).
The mod-p polynomial and Jacobian are derived in PASS7.md, not inferred from sampling.
"""
from screen2 import *

def polyadd(a,b,p):return tuple((x+y)%p for x,y in zip(a,b))
def polysub(a,b,p):return tuple((x-y)%p for x,y in zip(a,b))
def sc(a,k,p):return tuple(x*k%p for x in a)
def run(key,idx):
 H,L,P,path,rhs=data(key,idx);p=L.p;M=p**2;out=[]
 R=[r for r in rhs]
 for ch,r in [(0,r) for r in range(p)]+[(1,0)]:
  if not H.path_possible_full(P,path,ch,(r,0),1):continue
  f0=L.red(L.F((r,0),ch),p)
  if f0==L.zero or f0 not in L.roots:continue
  origin=L.fun((r,0),ch)
  def psi(x,y,mod=p):
   f=L.fun((r+p*x,p*y),ch);d=[(i-j)%L.p**5 for i,j in zip(f,origin)];assert all(i%p==0 for i in d);return tuple(i//p%mod for i in d)
  f1,fm,fy=psi(1,0),psi(-1,0),psi(0,1)
  A=sc(polysub(f1,fm,p),pow(2,-1,p),p);C=sc(polyadd(f1,fm,p),pow(2,-1,p),p);D=fy
  # The shared Galois character of the three logarithm slopes forces C,D collinear.
  assert (C[0]*D[1]-C[1]*D[0])%p==0
  assert (A[0]*D[1]-A[1]*D[0])%p!=0
  def value(x,B):return tuple((a*x+c*x*x+d*B)%p for a,c,d in zip(A,C,D))
  def J(x):
   j=tuple((a+2*c*x)%p for a,c in zip(A,C));return j,(j[0]*D[1]-j[1]*D[0])%p
  # Regression against the entire square chart, all 121 points.
  assert all(psi(x,y)==value(x,y*y) for x,y in P.digits)
  squares={y*y%p for y in range(p)};roots=[]
  for rr in R:
   diff=[(a-b)%p**5 for a,b in zip(rr,origin)];assert all(x%p==0 for x in diff);target=tuple(x//p%p for x in diff)
   for x,B in product(range(p),repeat=2):
    if value(x,B)!=target:continue
    j,det=J(x);rec=dict(rhs=rr,X=x,B=B,det=det,first_column=j,second_column=D)
    if B not in squares:rec['result']='nonsquare mod p'
    elif B:rec['result']='unit-square; two ordinary lifts' if det else 'unit-square; singular invariant root'
    elif not det:rec['result']='zero B; singular invariant root'
    else:
     # Lift the invariant root using the mod-p derivative, even if the
     # next digit of B is not represented by any ordinary b.
     v=psi(x,0,M);delta=[(d//p-u)%M for d,u in zip(diff,v)];assert all(z%p==0 for z in delta);u,w=[z//p for z in delta];di=pow(det,-1,p)
     dx=(D[1]*u-D[0]*w)*di%p;dB=(-j[1]*u+j[0]*w)*di%p
     rec.update(X_lift=x+p*dx,B_lift=p*dB,result='odd valuation B; excluded' if dB else 'zero B to depth two; unresolved')
    roots.append(rec)
  print(key,idx,ch,r,'A,C,D',A,C,D,'roots',[(z['X'],z['B'],z['det'],z['result']) for z in roots],flush=True)
  out.append(dict(chart=ch,r=r,A=A,C=C,D=D,roots=roots))
 return out
if __name__=='__main__':
 key=tuple(map(int,sys.argv[1:4]));idx=int(sys.argv[4]);out=run(key,idx);json.dump(out,open('invariant_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
