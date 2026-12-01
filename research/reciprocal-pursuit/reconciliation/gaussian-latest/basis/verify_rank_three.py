"""Verify three independent F-points and their exact two-cover identifications."""
from pathlib import Path
import json,sys
from cypari2 import Pari
here=Path(__file__).resolve().parent
if len(sys.argv)>1:
    d=Path(sys.argv[1]); files=[d/'selmer_quadrics.json',d/'mask2-point.json',d/'mask4-point.json']
else:
    files=[here.parent/'continuation-selmer/receipts/w-two-quadrics.json',here/'mask2-point.json',here.parent/'rank-next-selmer/mask4-point.json']
old,m2,m4=[json.loads(f.read_text()) for f in files]
p=Pari();p.allocatemem(400_000_000,silent=True);p('fy='+old['field']+';F=nfinit(fy);one=Mod(1,fy);')
p('cc=one*['+','.join(old['cubic_coefficients'])+'];H=Pol(concat([1],cc));alpha=Mod(x,H);E=ellinit([0,cc[1],0,cc[2],cc[3]],F);')
p('t0=Mod(y,fy);i0=-(t0^5-10*t0^3+4*t0+1)/(5*t0^4-10*t0^2);tt=t0+i0; bb=(i0-tt)*(4*i0^3+3*tt*i0^2+2*tt^2*i0+tt^3);ce=(i0-tt)*(6*i0^2+3*tt*i0+tt^2);dd=(i0-tt)*(4*i0+tt);gx=-ce+bb^2/4;gy=-dd+bb*ce/2-bb^3/8;P1=[gx,gy];')
for r,coords in [(m2,m2['old_weierstrass']),(m4,[m4['x'],m4['y']])]:
    k=r['mask'];co=next(c['sum_basis'][0] for c in old['covers'] if c['selmer_mask']==k)
    p(f'P{k}=one*['+','.join(coords)+'];dsq=Mod(Polrev(one*['+','.join(co)+']),H);'
      'Z=Mod(Polrev(one*['+','.join(r['cubic_square_root'])+']),H);')
    assert p(f'P{k}[1]-alpha==dsq*Z^2')
p('PP=[P1,P2,P4];')
assert p('vecmin(apply(P->ellisoncurve(E,P),PP)) && #nfroots(F,lift(H))==0')
p('evalF(z)=subst(lift(z),y,res);')
p('heightmat=ellheightmatrix(E,PP);')
rows=[];span={0}
for q in p.primes([7,500]):
    q=int(q)
    if q in (7,19,41,53,151):continue
    for y in p.polrootsmod(p('fy'),q):
        p(f'res=Mod({int(y.lift())},{q});')
        try: p('cr=apply(evalF,cc);px=apply(P->evalF(P[1]),PP);')
        except Exception:continue
        for a in p('polrootsmod(Pol(concat([1],cr)))'):
            p('rt='+str(a)+';vv=lift(px-rt*vector(3,k,1));')
            vs=list(map(int,p('vv')))
            if 0 in vs:continue
            bits=[int(pow(v,(q-1)//2,q)==q-1) for v in vs]
            vector=sum(b<<j for j,b in enumerate(bits))
            if vector in span:continue
            span|={v^vector for v in span}
            rows.append(dict(prime=q,residue_y=int(y.lift()),cubic_root=int(a.lift()),
                        x_minus_root=vs,nonsquare_bits=bits))
            if len(span)==8:break
        if len(span)==8:break
    if len(span)==8:break
assert len(span)==8
print(json.dumps(dict(independent_masks=[1,2,4],finite_witnesses=rows,
        canonical_pairing_matrix=[[float(p('heightmat')[j,k]) for k in range(3)] for j in range(3)]),indent=2))
