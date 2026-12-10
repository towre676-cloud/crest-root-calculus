#!/usr/bin/env python3
"""Independent standard-library audit of 194 rational Fricke Bezout certificates.

Does not trust the producer's quartic coefficients: derives them independently
from the three branch-square roots using fractions.Fraction. Checks each of 388
homogeneous degree-seven Bézout polynomials by integer coefficient convolution.
"""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import json, sys, csv

HERE=Path(__file__).resolve().parent


def coeffs(q):
    s=[q*q, ((q+3)/(q-1))**2, ((q-3)/(q+1))**2]
    e1=sum(s)
    e2=s[0]*s[1]+s[0]*s[2]+s[1]*s[2]
    e3=s[0]*s[1]*s[2]
    aa=-e1;bb=e2;cc=-e3
    p=[bb*bb-4*aa*cc,-8*cc,-2*bb,Q(0),Q(1)]
    h=[4*cc,4*bb,4*aa,Q(4),Q(0)]
    den=1
    for r in p+h:
        den=den*r.denominator//gcd(den,r.denominator)
    integral=[int(r*den) for r in p+h]
    cont=gcd(*integral)
    return [v//cont for v in integral[:5]],[v//cont for v in integral[5:]]


def poly_mul(a,b):
    o=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):o[i+j]+=x*y
    return o


def check(cert):
    q=Q(cert['q'])
    assert q not in (Q(-3),Q(-1),Q(0),Q(1),Q(3))
    F,G=coeffs(q)
    assert F==cert['quartic_F'] and G==cert['quartic_G']
    U=cert['bezout_for_a7'];V=cert['bezout_for_b7'];M=int(cert['common_multiplier'])
    assert len(F)==len(G)==5 and len(U)==len(V)==8 and M>0
    for witness,target in [(U,7),(V,0)]:
        o1=poly_mul(witness[:4],F)
        o2=poly_mul(witness[4:],G)
        o=[x+y for x,y in zip(o1,o2)]
        assert o==[M if j==target else 0 for j in range(8)]
    cplus=max(sum(abs(i) for i in F),sum(abs(i) for i in G))
    cminus=max(sum(abs(i) for i in U),sum(abs(i) for i in V))
    C=max(cplus,cminus)
    assert (cplus,cminus,C)==(int(cert['Cplus']),int(cert['Cminus']),int(cert['C4']))
    H=int(cert['H_w'])
    assert H**18<=16**15*C**5<(H+1)**18
    return H


def verify(path, original=None):
    data=json.loads(Path(path).read_text())
    assert data['count']==97 and len(data['rows'])==97
    rows=[]
    originals={}
    if original:
        if Path(original).suffix.lower()=='.csv':
            with open(original,newline='') as f:
                originals={int(r['q']):r for r in csv.DictReader(f)}
        else:
            j=json.loads(Path(original).read_text())
            originals={r['q']:r for r in j['rows']}
    improved=0
    for i,row in enumerate(data['rows']):
        q=i+4
        assert row['q']==q
        star=Q(3*(q+1),q-3)
        assert Q(row['fricke_q'])==star
        h=check(row['original_cert'])
        hs=check(row['fricke_cert'])
        assert (int(row['H_original']),int(row['H_fricke']))==(h,hs)
        assert int(row['H_optimal'])==min(h,hs)
        chosen='fricke' if hs<h else 'original'
        assert row['selected']==chosen
        improved+=hs<h
        if originals:
            original_row=originals[q]
            assert int(original_row['C4'])==int(row['original_cert']['C4'])
            if 'upper_H_w' in original_row:
                assert int(original_row['upper_H_w'])==h
            else:
                assert int(original_row['m'])>0
                m=int(original_row['m'])
                Hz=int(original_row['height_upper'])
                assert Hz**18<=m**18*16**15*int(row['original_cert']['C4'])**5<(Hz+1)**18
        rows.append((q,str(star),h,hs,min(h,hs),chosen))
    assert improved==32
    assert rows[0][:4]==(4,'15',638822,2205360)
    assert next(r for r in rows if r[0]==48)[2:4]==(72423674545,975885208)
    assert next(r for r in rows if r[0]==96)[2:4]==(2310403996302,31165877878)
    print('PASS 97 integer q, 194 independently rederived quartic pairs,',
          '388 exact degree-7 Bezout identities,',improved,'improved Fricke charts')
    return rows

if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'fricke_height_4_100.json'
    original=Path(sys.argv[2]) if len(sys.argv)>2 else HERE.parent/'s3-density-height'/'rankone_height_summary.csv'
    verify(path,original)