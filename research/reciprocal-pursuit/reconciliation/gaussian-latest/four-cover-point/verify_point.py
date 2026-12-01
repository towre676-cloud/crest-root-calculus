"""Verify a rational point on the fixed four-cover and its maps to the old elliptic curve."""
import json
from pathlib import Path
import sys
from cypari2 import Pari
here=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here/'model'
pt=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else here/'point.json'
def read(path):return json.loads(path.read_text())
ec=read(base/'receipts'/'w-two-quadrics.json')
old=next(s for s in ec['covers'] if s['selmer_mask']==2)
k=read(base/'primitive_model.json')
four=read(base/'four_cover.json')
pr=read(pt)
p=Pari();p.allocatemem(450_000_000,silent=True)
p('fy='+ec['field']+';Mabs='+four['absolute_field']+';gen=Mod(x,Mabs);lf=Mod('+four['y_embedding']+',Mabs);rt4=Mod('+four['theta_embedding']+',Mabs);ep4=Mod('+four['epsilon']+',Mabs);')
p('emb(a)=subst(lift(a),y,lf)')
p('z=Mod(1,fy)*['+','.join(pr['coordinates'])+'];zz=sum(j=1,4,emb(z[j])*gen^(j-1));s=Mod('+pr['quartic_x']+',fy);sc=Mod('+pr['scalar']+',fy);')
assert p('zz!=0 && sc!=0 && ep4*zz^2*emb(sc)==emb(s)-rt4')
p('W=1/sc;U=s/sc; rootnorm=Mod('+four['lead_norm_epsilon_sqrt']+',fy);')
p('thbas=matrix(40,40,i,j,polcoef(lift(lf^((j-1)%10)*rt4^((j-1)\\10)),i-1));thinv=thbas^-1;')
p('coo(z)=my(cc=thinv*vectorv(40,j,polcoef(lift(z),j-1)));vectorv(4,k,Mod(sum(i=0,9,cc[1+i+10*(k-1)]*y^i),fy));')
p('Nm=matdet(Mat(vector(4,j,coo(zz*rt4^(j-1))))); V=rootnorm*Nm/W^2;fq=Polrev(Mod(1,fy)*['+','.join(k['q'])+']);')
assert p('V^2==subst(fq,x,s)')
p('cub=Pol(concat([1],Mod(1,fy)*['+','.join(ec['cubic_coefficients'])+']));al=Mod(x,cub); delta=Mod(Polrev(Mod(1,fy)*['+','.join(old['sum_basis'][0])+']),cub);nold=Mod('+old['norm_square_root']+',fy);')
p('vb=Mod(1,fy)*['+';'.join(','.join(row) for row in k['basis'])+'];vv=Mod(1,fy)*['+','.join(row[2] for row in old['sum_basis'])+'];M2=matrix(3,3,i,j,vv[i+j-1]);w0=vb[,1];R=s*vb[,2]+vb[,3];zt=(R~*M2*R)*w0-2*(w0~*M2*R)*R;Z3=sum(j=1,3,zt[j]*al^(j-1));')
p('urz=lift(delta*Z3^2);xx=polcoef(urz,0,x)/V^2;yy=nold*norm(Z3)/V^3;')
assert p('polcoef(urz,1,x)==-V^2 && polcoef(urz,2,x)==0 && yy^2==subst(cub,x,xx)')
p('Pt=Mod(1,fy)*['+','.join(pr['elliptic_point'])+'];')
assert p('xx==Pt[1] && (yy==Pt[2]||yy==-Pt[2])')
print(json.dumps(dict(nonzero_projective_coordinates=True,quartic_algebra_identity=True,
    rational_point_on_two_quadrics=True,quartic_ordinate_verified=True,
    elliptic_map_sign=1 if p('yy==Pt[2]') else -1,
    upper_cover_translate_mask=pr['mask'])))
