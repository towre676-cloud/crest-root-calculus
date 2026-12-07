"""Synchronized 11-primary sieve on the three original quotient maps.
The finite-field upper sets allow independent ordinate signs and independent
reductions at the two places over a split prime. No assumed rational heights.
"""
from screen2 import *
from basis_witnesses import POINTS,coeff,card

class FF:
 def __init__(self,q,d,split):
  self.q=q;self.d=d%q;self.split=split;self.zero=(0,0);self.one=(1,0)
 def add(self,x,y):q=self.q;return ((x[0]+y[0])%q,(x[1]+y[1])%q)
 def sub(self,x,y):q=self.q;return ((x[0]-y[0])%q,(x[1]-y[1])%q)
 def scl(self,k,x):q=self.q;return (k*x[0]%q,k*x[1]%q)
 def mul(self,x,y):q=self.q;return ((x[0]*y[0]+self.d*x[1]*y[1])%q,(x[0]*y[1]+x[1]*y[0])%q)
 def inv(self,x):q=self.q;return self.scl(pow((x[0]*x[0]-self.d*x[1]*x[1])%q,-1,q),(x[0],-x[1]))
 def div(self,x,y):return self.mul(x,self.inv(y))
 def elements(self):return product(range(self.q),range(1 if self.split else self.q))
 def embed(self,a,b=0,rt=None):
  q=self.q
  a,b=mod(a,q),mod(b,q)
  return ((a+rt*b)%q,0) if self.split else (a,b)
 def eadd(self,P,Q,E):
  if P is None:return Q
  if Q is None:return P
  x,y=P;u,v=Q;a,b,_=E
  if x==u:
   if self.add(y,v)==self.zero:return None
   m=self.div(self.add(self.add(self.scl(3,self.mul(x,x)),self.scl(2*a,x)),(b%self.q,0)),self.scl(2,y))
  else:m=self.div(self.sub(v,y),self.sub(u,x))
  w=self.sub(self.sub(self.sub(self.mul(m,m),(a%self.q,0)),x),u);z=self.sub(self.mul(m,self.sub(x,w)),y)
  return w,z
 def emul(self,P,n,E):
  R=None
  while n:
   if n&1:R=self.eadd(R,P,E)
   n//=2
   if n:P=self.eadd(P,P,E)
  return R

def abs11(x,p=11):x%=p;return min(x,p-x)

def candidate_coords(L,ch,z):
 p=L.p;U,V=L.basis['basis'];ans=[]
 for n,l in L.images(tuple(z),ch):
  u=L.mul(l,L.inv(n));zz=L.sub(u,L.scale(L.mp(Q(L.a,3)),L.mul(u,u)));assert L.red(zz,p*p)==L.zero
  r=L.roots[tuple(x//(p*p)%p for x in zz)];a=r[0]*pow(U['log_over_p'],-1,p)%p;b=r[1]*pow(V['log_over_p'],-1,p)%p
  ans.append(min((a,b),((-a)%p,(-b)%p)))
 return tuple(ans)

def reduction(H,path,q,which):
 C,L=H.C,H.L;s,d,c=C.key;E=L.E;co=coeff(E);p=L.p
 P=Loc(q,C.F,C.forms,C.basis,which)
 if P.kind=='ram':return None
 split=P.kind=='split';N=card(E,q);ct=sf(c*d);Et=elliptic_roots(s,ct);Nt=card(Et,q);order=N if split else N*Nt
 if order%p or order%(p*p)==0:return None
 F=FF(q,d,split);rt=P.rt%q if split else None
 def e(x,y=0):return F.embed(x,y,rt)
 # Exact rational bases G and H of index prime to 11, same as at p.
 G0=POINTS[s,c][0];H0=POINTS[s,ct][0]
 ratio=Q(ct,c*d);lam=isqrt(ratio.denominator);assert ratio==Q(1,lam*lam)
 gx,gy=Q(G0[0],G0[1]**2),Q(G0[2],G0[1]**3)
 hx,hy=Q(H0[0],H0[1]**2)*lam**2/d,Q(H0[2],H0[1]**3)*lam**3/d**2
 G=(e(gx),e(gy));V=(e(hx),e(0,hy))
 def cubic(x):
  y=F.one
  for t in E:y=F.mul(y,F.sub(x,e(t)))
  return y
 for x,y in (G,V):assert F.mul(y,y)==cubic(x)
 m=order//p;g,h=[F.emul(R,m,co) for R in (G,V)];gen=g or h
 if gen is None:return None
 assert F.emul(gen,p,co) is None
 powers={F.emul(gen,i,co):i for i in range(p)};assert len(powers)==p
 g0,h0=powers[g],powers[h];lookup={None:0}
 for R,k in powers.items():
  if R is None:continue
  x=R[0];a=abs11(k)
  assert x not in lookup or lookup[x]==a;lookup[x]=a
 squares={F.mul(y,y):y for y in F.elements()};assert len(squares)==((q if split else q*q)+1)//2
 @lru_cache(None)
 def coord(x):
  if x is None:return 0
  f=cubic(x);assert f in squares
  R=F.emul((x,squares[f]),m,co)
  # Any actual rational projection is in the known primary subgroup;
  # with group order divisible exactly once this is the whole 11 part.
  return lookup[None if R is None else R[0]]
 good=set();count=0;examples={}
 for ch,z in [(0,z) for z in F.elements()]+[(1,F.zero)]:
  if not H.path_possible_full(P,path,ch,z,1):continue
  A,B=(z,F.one) if ch==0 else (F.one,z)
  w2=e(c)
  for a,b in C.forms:w2=F.mul(w2,F.add(F.scl(a,A),F.scl(b,B)))
  if w2 not in squares:continue
  vals=[]
  for i in range(3):
   if B==F.zero:x=None
   else:x=F.div(F.scl(L.D,F.mul(A,F.sub(B,A))),F.mul(B,B))
   vals.append(coord(x));A,B=B,F.sub(B,A)
  vals=tuple(vals);good.add(vals);count+=1;examples.setdefault(vals,(ch,z))
 return dict(q=q,which=which,split=split,order=order,coeff=[g0,h0],admissible=count,tuples=sorted(good),examples=[(v,examples[v]) for v in sorted(good)])

def run(key,idx,limit=400):
 H,L,P,path,rhs=data(key,idx);p=L.p
 rec=json.load(open('refine_'+'_'.join(map(str,key))+'_'+str(idx)+'.json'))
 cur=[]
 for row in rec['discs']:
  assert row['det'] and row['rhs']==1
  c=candidate_coords(L,row['ch'],row['z']);cur.append(dict(ch=row['ch'],z=row['z'],coords=c))
 print(key,'initial',len(cur),'tuples',len({r['coords'] for r in cur}),flush=True);allc=cur.copy();receipts=[]
 for q in prime_list(limit):
  if q in H.C.bad or q in (2,p):continue
  N=card(L.E,q);Nt=card(elliptic_roots(key[0],sf(key[1]*key[2])),q);split=pow(key[1]%q,(q-1)//2,q)==1;order=N if split else N*Nt
  if order%p or order%(p*p)==0:continue
  for which in range(2 if split else 1):
   r=reduction(H,path,q,which)
   if r is None:continue
   g,h=r['coeff'];good=set(r['tuples']);before=len(cur)
   cur=[row for row in cur if tuple(abs11(a*g+b*h) for a,b in row['coords']) in good]
   r['before']=before;r['after']=len(cur);receipts.append(r)
   print(key,q,which,'order',r['order'],'coeff',r['coeff'],'admissible',r['admissible'],'tuple count',len(good),'left',len(cur),flush=True)
   json.dump(dict(key=key,idx=idx,initial=allc,left=cur,receipts=receipts),open('quadratic_mw_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
   if not cur:return
if __name__=='__main__':run(tuple(map(int,sys.argv[1:4])),int(sys.argv[4]),int(sys.argv[5]) if len(sys.argv)>5 else 400)
