"""Cross-check compressed full signature census against independent stored certificates.

The 3,724-case source data were independently verified in original archive.
Checks every prime-twist case in the original 3,724 inputs (not just selected)
and the 192 reduced classes modulo 840 for q5/q9, both twist signs.
"""
from pathlib import Path
import sys,json,math,collections
sys.path.insert(0,str(Path(__file__).resolve().parent))
import character_atlas as ca
BASE=Path(__file__).resolve().parent
models={q:ca.character_dim_data(q) for q in range(4,101)}


def signature(model,p):
    assert p%2 and all(p%ell for ell in model['odd'])
    sig=sum((0 if pow(p%ell,(ell-1)//2,ell)==1 else 1)<<i
            for i,ell in enumerate(model['odd']))
    return p%8,sig


def main():
    src=json.loads((BASE/'s3_census.json').read_text())['records']
    primes=0
    for rec in src:
        q,A=rec['q'],rec['A']
        p=abs(A)
        if p<3 or any(p%d==0 for d in range(2,math.isqrt(p)+1)):continue
        m=models[q]
        if any(p%ell==0 for ell in m['odd']):continue
        p8,sig=signature(m,p)
        actual=ca.compute_dim(m,1 if A>0 else -1,p8,sig)
        assert actual==rec['selmer_dimension'],(q,A,p8,sig,actual,rec['selmer_dimension'])
        primes+=1
    assert primes==1178,primes
    print('PASS',primes,'prime twists from independent entire 3724-input source data',flush=True)

    old=json.loads((BASE/'joint_840_atlas.json').read_text())
    order=old['family_order'];print('atlas family order',order,flush=True)
    count=0
    for row in old['rows']:
        p=row['residue']
        for i,(q,sign) in enumerate(((5,1),(5,-1),(9,1),(9,-1))):
            m=models[q];p8,sig=signature(m,p)
            actual=ca.compute_dim(m,sign,p8,sig)
            assert actual==row['selmer_dimensions'][i],(q,sign,p,actual,row)
            count+=1
    assert count==768
    print('PASS',count,'independent q5/q9 exact residue-class dimension comparisons',flush=True)

    ext=json.loads((BASE/'prime_progressions_100.json').read_text())['proof_rows']
    count=0
    for row in ext:
        q,p,sign=row['q'],row['prime_residue'],row['sign']
        m=models[q];p8,sig=signature(m,p)
        actual=ca.compute_dim(m,sign,p8,sig)
        assert actual==2,(q,p,sign,actual)
        count+=1
    assert count==194
    print('PASS',count,'independent two-prime certified progression seeds',flush=True)

if __name__=='__main__':main()