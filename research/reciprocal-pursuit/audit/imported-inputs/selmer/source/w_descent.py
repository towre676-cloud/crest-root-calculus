"""Bind the odd S-class proof to the exact S-units used in the handoff's descent.
Run from the em79 directory. All changes to the GP program are in memory.
"""
from pathlib import Path
import json, os
from cypari2 import Pari
p=Pari();p.allocatemem(1500_000_000,silent=True)
w=json.loads(Path('wdesc.json').read_bytes())
cc=json.loads(Path(os.environ.get('W_CLASS_CERT',Path(__file__).resolve().parent/'w-class.json')).read_bytes())
assert cc['S']==[2,3,5,7,11,13,17,19,23,151] and cc['after_dyadic_tests']==[0,1]
p('read("selmer.gp")')
p('hcert='+cc['H']+';expected=polredbest(polcompositum(hcert,x^2+1)[1])')
from unit_lattice import install_checkunits
install_checkunits(p,cc['S'])
s=Path('ell2descM.gp').read_text()
# Strip comments, preserve GP function bodies as one parse unit.
s='\n'.join(line.split(chr(92)*2)[0] for line in s.splitlines())
s=s[s.index('descB(BP,P)'):].strip()
old='my(n=#gens);'
assert s.count(old)==1
s=s.replace(old,'''if(Vec(addq)!=[3,5,7,11,13,17,23],error("S changed"));
 if(!bnfcertify(bnfL),error("base BNF"));if(!nfisisom(expected,polredbest(Lp)),error("degree 30 field"));
 checkunits(B,gens,SPb);
 my(n=#gens);''')
s=s.replace('nfislocalpower(nf, v, Px, 2)','(!vecsum(sqclass(nf,v,Px)))')
# Optional certificate for a known point on the integral monic cubic.
if 'W_KUMMER_X' in os.environ:
    x_known=os.environ['W_KUMMER_X']
    assert s.count('my(Sel=matker(C));')==1
    s=s.replace('my(Sel=matker(C));', 'my(Sel=matker(C)); C_SEL=lift(Sel); C_GEN=gens; C_LP=Lp; C_NF=nfp; C_K=lift(rnfeltreltoabs(rnf,Mod(('+x_known+')-x,P)));')
p(s.replace('\n',' '))
p('FY='+w['FY']+'; P=Mod(1,FY)*(x^3+('+w['curve'][0]+')*x^2+('+w['curve'][1]+')*x+('+w['curve'][2]+'));setrand(5)')
result=int(p('descB(FY,P)'))
assert result==3
print("Unconditional W upper bound:",result)
