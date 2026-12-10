"""Produce exhaustive local Kummer witness bases for every possible prime-twist
squareclass at each old bad place, q=4..100. Local images certified by size.
"""
import sys,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import character_atlas as c
sys.path.insert(0,str(Path(__file__).resolve().parent))
import scan_s3 as s
from local_kummer import pivots


def run():
    allrows=[]
    for q in range(4,101):
        m,rr=s.roots(q)
        model=c.character_dim_data(q)
        for sign in (1,-1):
            for unit in (1,3,5,7):
                es=[sign*unit*r*r for r in rr]
                vectors,witness=s.local_basis(es,2)
                assert len(pivots(vectors))==3
                allrows.append(dict(q=q,sign=sign,place=2,local_prime_unit=unit,
                                    elliptic_roots=es,Kummer_witnesses=witness,
                                    image_dimension=3))
            for ell in model['odd']:
                for char in (0,1):
                    unit=1 if char==0 else c.nonsquare_mod_prime(ell)
                    es=[sign*unit*r*r for r in rr]
                    vectors,witness=s.local_basis(es,ell)
                    assert len(pivots(vectors))==2
                    allrows.append(dict(q=q,sign=sign,place=ell,local_prime_unit=unit,
                                        elliptic_roots=es,Kummer_witnesses=witness,
                                        image_dimension=2,local_sign_character=char))
        print('q',q,'local witnesses recorded',sum(z['q']==q for z in allrows),flush=True)
    out={'scope':'All old-place local squareclass configurations for signed rational prime twists q=4..100; new-prime images span via torsion',
         'complete_local_groups':len(allrows),'rows':allrows}
    path=Path(str(Path(__file__).resolve().parent/'local_kummer_witnesses_4_100.json'))
    path.write_text(json.dumps(out,separators=(',',':'))+'\n')
    return out

if __name__=='__main__':run()