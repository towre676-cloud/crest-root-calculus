"""Verify one simultaneous infinite progression of 29 S3 curve equations."""
import json,math
from pathlib import Path
from fast_periodic_rank import rank,QS
from verify_s3 import is_prime

def main():
    obj=json.loads(Path(__file__).with_name('simultaneous_prime_ladders.json').read_text())
    best=obj['top'][0];p=best['prime_seed'];assert p==223 and is_prime(p)
    cases={tuple(x) for x in best['families']}
    assert len(cases)==best['family_count']==29
    for q,sign in cases:
        assert sign in (-1,1)
        rr,D,S0=QS[q]
        assert D%p and rank(q,p,sign)==2
    M=math.lcm(*(8*math.prod(ell for ell in QS[q][2] if ell!=2) for q,_ in cases))
    assert str(M)==best['joint_modulus']
    assert math.gcd(M,p)==1
    invert_pairs=[(4,15),(5,9),(6,7)]
    duplicate=[((q,sg),(qstar,-sg)) for q,qstar in invert_pairs
               for sg in (-1,1) if (q,sg) in cases and (qstar,-sg) in cases]
    assert len(duplicate)==5
    print('PASS',len(cases),'simultaneous exact rank-zero seed cases;',
          len(cases)-len(duplicate),'after the five known twist inversions')
    print('prime progression: p = 223 mod',M,'digits',len(str(M)))
if __name__=='__main__':main()