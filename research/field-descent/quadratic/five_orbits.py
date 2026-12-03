"""Five residual rational twists. Run beside audit.py with assertions on.
The six unknown classes on each form one orbit, so one representative suffices.
This reduction does not determine the points of the representative.
"""
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parent.parent))
from finish import quintic
from rational import solve,p,normalized,sf
from fractions import Fraction as F
from orbit_height import elliptic_chart
def mul(M,N):
 a,b,c,d=M;u,v,w,z=N
 return (a*u+b*w,a*v+b*z,c*u+d*w,c*v+d*z)
def matinv(M):
 a,b,c,d=M
 return (d,-b,-c,a)
def action(M,ds,B):
 a,b,c,d=M
 def evaluate(u,v):
  if not u:return v
  assert F(-v,u) in B
  return u*ds[B.index(F(-v,u))]
 return tuple(sf(evaluate(a-t*c,b-t*d)*evaluate(c,d)) for t in B)
for s,c in [(6,-13),(8,-13),(10,-13),(17,-13),(14,39)]:
 f=quintic(s,c)
 B,d,o,m=normalized(f)
 j=solve(f)
 assert list(map(int,p.ellrank(elliptic_chart(f,s))[:2]))==[2,2]
 assert len(j['unresolved'])==6
 x=p('x')
 F6=p.subst(p.Polrev(f),x,1/(x-s))*(x-s)**6
 assert F6==p.subst(F6,x,1-x)==p.subst(F6,x,1/(1-x))*(1-x)**6
 # v=s+L/(mt+o)
 T=(s*m,s*o+f[-1],m,o)
 gens=[mul(matinv(T),mul(g,T)) for g in [(0,1,-1,1),(-1,1,0,1)]]
 queue=[tuple(j['unresolved'][0])]
 seen=set()
 while queue:
  ds=queue.pop()
  if ds in seen:continue
  seen.add(ds)
  queue+=[action(g,ds,B) for g in gens]
 print('s, scale, representative, orbit size:',s,c,min(seen),len(seen),flush=True)
 assert seen==set(map(tuple,j['unresolved']))

