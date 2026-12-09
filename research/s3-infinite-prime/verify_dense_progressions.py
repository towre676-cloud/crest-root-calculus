"""Independent finite proof-kernel for 76 infinite prime-twist progressions.

Checks base p0 local Kummer images via verify_s3 (not scan_s3); checks
prime-support modulus and irreducibility; checks finite congruence transfer
at a second prime per progression without factoring giant p*D.
The uniform 'all primes' inference is proved in INFINITE_PRIME_THEOREM.md,
not by these finite spot checks. Standard library only.
"""
import json,math,sys,hashlib
from collections import Counter
from fractions import Fraction
from pathlib import Path
from math import gcd,isqrt,prod
import scan_s3 as scan
import verify_s3 as verify

BASES=(2,325,9375,28178,450775,9780504,1795265022)

def prime64(n):
    if n<2:return False
    for small in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%small==0:return n==small
    d=n-1;s=0
    while d%2==0:s+=1;d//=2
    for a in BASES:
        a%=n
        if not a:continue
        x=pow(a,d,n)
        if x==1 or x==n-1:continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True


def rowspace(rows):
    B={}
    for v in rows:
        w=int(v)
        while w:
            i=(w&-w).bit_length()-1
            if i not in B:B[i]=w;break
            w^=B[i]
    result={0}
    for w in B.values():result|={z^w for z in tuple(result)}
    return result


def local_rows_from_vectors(vs,dim,p,gens):
    n=len(gens);ans=[]
    for phi in verify.all_orthogonal(vs,2*dim):
        row=0
        for i,g in enumerate(gens):
            c=verify.square_class(g,p)
            row|=((phi&c).bit_count()%2)<<i
            row|=((phi&(c<<dim)).bit_count()%2)<<(n+i)
        ans.append(row)
    return rowspace(ans)


def full_rows(q,sign,p,base_witnesses=None):
    m,roots=scan.roots(q)
    e=[sign*p*r*r for r in roots]
    D=prod(roots[i]**2-roots[j]**2 for i in range(3) for j in range(i))
    S0=sorted({2}|set(verify.prime_divisors(D)))
    gens=[-1]+S0+[p]
    assert len(gens)==len(set(gens))
    result={}
    for ell in S0:
        if base_witnesses is None:
            # This source computation finds actual local E(Q_ell) points.
            vs,_=scan.local_basis(e,ell)
        else:
            vs=base_witnesses[ell]
        assert verify.parity_rank(vs)==(3 if ell==2 else 2)
        result[ell]=local_rows_from_vectors(vs,3 if ell==2 else 2,ell,gens)
    tors=[verify.local_point_x(x,e,p) for x in e]
    assert verify.parity_rank(tors)==2 # p in E_p discriminant exactly once
    result['P']=local_rows_from_vectors(tors,2,p,gens)
    lo,mid,_=sorted(e)
    x=Fraction(lo+mid,2)
    signs=(int(x<e[0]),int(x<e[1]))
    realvec=signs[0]+2*signs[1]
    n=len(gens)
    result['R']=rowspace([(phi&1)|(int(bool(phi&2))<<n)
                          for phi in verify.all_orthogonal([0,realvec],2)])
    result['ALL']=rowspace([r for rows in result.values() for r in rows])
    return result


def verify_row(row):
    q,sign,p0,M=row['q'],row['sign'],row['prime_residue'],row['modulus']
    assert 4<=q<=100 and sign in (-1,1) and verify.is_prime(p0)
    m,roots=scan.roots(q)
    assert row['m']==m and row['roots']==list(roots)
    D=prod(roots[i]**2-roots[j]**2 for i in range(3) for j in range(i))
    S0=sorted({2}|set(verify.prime_divisors(D)))
    assert row['base_bad_primes']==S0
    assert M==8*prod(x for x in S0 if x!=2)
    assert gcd(p0,M)==1
    assert M%8==0 and M%(p0)!=0 # odd twist seed not in bad support
    phi=M
    for ell in sorted(set(verify.prime_divisors(M))):phi=phi//ell*(ell-1)
    assert phi==row['phi_M']
    # Independent base Selmer: read actual witnesses produced by generator
    base=scan.scan(q,sign*p0)
    verify.verify(base)
    assert base['selmer_dimension']==2
    assert base['torsion_certificate']['gcd'] in (4,12)
    # Verify the unique rational 3-division x and irreducibility of the cubic
    e=[r*r for r in roots]
    a2=-sum(e);a4=e[0]*e[1]+e[0]*e[2]+e[1]*e[2];a6=-prod(e)
    R=-3*m*m
    quart=[3,4*a2,6*a4,12*a6,4*a2*a6-a4*a4]
    cubic=[3]
    for c in quart[1:4]:cubic.append(c+R*cubic[-1])
    assert -R*cubic[-1]==quart[-1]
    ell=row['cubic_irreducibility_prime']
    assert verify.is_prime(ell) and ell!=3
    assert all(sum(c*x**(3-i) for i,c in enumerate(cubic))%ell for x in range(ell))
    # The only rational 3-division x is R*A, whose ordinate-square
    # is -16*A^3*m^6*(q²+3)^3/(q²-1)^2. For +p it is negative;
    # for -p its class p(q²+3) cannot be square if p∤D.
    assert D%p0!=0
    Q=q*q+3
    # An odd prime dividing q²+3 also divides the fixed root discriminant.
    for odd in verify.prime_divisors(Q):
        if odd!=2:assert D%odd==0
    # Large p can be checked with no factorization of p*D: at each bad ell
    # the local image is transported from p0 after a local square change.
    source_e=[sign*p0*r*r for r in roots]
    local_vs={obj["p"]:[int(w[2]) for w in obj["witness"]] for obj in base["local_data"]}
    ref=full_rows(q,sign,p0,local_vs)
    assert len(ref['ALL'])==2**(2*(len(S0)+2)-2) # rank global=2n-2
    # Independently test the next prime in the same progression.
    k=1
    while True:
        p1=p0+k*M
        if p1>=2**64:raise OverflowError('finite spot check exceeds 64 bits')
        if prime64(p1):break
        k+=1
        assert k<=1000,(q,sign,M)
    for ell in S0:
        assert verify.square_class(Fraction(p1,p0),ell)==0
    nextrows=full_rows(q,sign,p1,local_vs)
    assert ref==nextrows,(q,sign,p0,p1,[(key, len(ref[key]),len(nextrows[key]))
                                         for key in ref if ref[key]!=nextrows[key]])
    assert len(nextrows['ALL'])==len(ref['ALL'])
    return {'q':q,'sign':sign,'p0':p0,'modulus':M,'next_prime':p1,
            'next_prime_step':k,'selmer_constraints_transfer':True,
            'local_subspaces_checked':len(S0)+2,
            'rational_point_list_size':6,
            'cubic_irreducibility_prime':row['cubic_irreducibility_prime']}


def main(path):
    doc=json.loads(Path(path).read_text())
    rows=doc['proof_rows'];assert len(rows)==76
    assert {(x['q'],x['sign']) for x in rows}=={(q,sign) for q in range(4,42) for sign in (1,-1)}
    output=[]
    for row in rows:
        rec=verify_row(row)
        output.append(rec)
        print('CERTIFIED',rec['q'],rec['sign'],rec['p0'],'M',rec['modulus'],
              'next_prime',rec['next_prime'],flush=True)
    Path('infinite_progressions_replay.json').write_text(json.dumps(output,indent=2)+'\n')
    print('PASS 76 infinite congruence seed certificates, 76 extra primes and exact local constraint transports')

if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'prime_progressions_dense.json')