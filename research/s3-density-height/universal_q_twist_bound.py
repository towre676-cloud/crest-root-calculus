"""Uniform all-integer-q effective bound for the S3 sextic families.

For every integer q>=4, signed squarefree A, rank(E_{q,A}(Q))<=1:
   H(z/m) <= 84672*q**47
and if |A| > 84672**6 * q**300, then C_{q,A}(Q) consists exactly of
its six rational Weierstrass points.

The proof is in UNIVERSAL_Q_STOPPING_THEOREM.md; this checker independently
compares the universal inequality with all 97 exact Sylvester certificates.
No floating-point arithmetic and no SymPy.
"""
from __future__ import annotations
import json,math,sys
from pathlib import Path

CONST = 84672
CUT_CONST = CONST ** 6


def parameter(q: int):
    if type(q) is not int or q < 4:
        raise ValueError('q must be an integer >=4')
    d1 = (q - 1)//math.gcd(q + 3, q - 1)
    d2 = (q + 1)//math.gcd(q - 3, q + 1)
    m = math.lcm(d1, d2)
    r = (m*q, m*(q+3)//(q-1), m*(q-3)//(q+1))
    assert m>0 and m<=q*q and r[0]>r[1]>r[2]>0
    assert all(x<=q**3 for x in r)
    return m, r


def quartic_coefficients(q: int):
    m, roots = parameter(q)
    r2 = [v*v for v in roots]
    S = sum(r2)
    Q = sum(r2[i]*r2[j] for i in range(3) for j in range(i))
    P = math.prod(r2)
    # From u=w^2=z^2/m^2 and the untwisted elliptic duplication law.
    # Taking a common multiple m^8 of both quartics is sufficient.
    F = (Q*Q-4*S*P, 8*P*m*m, -2*Q*m**4, 0, m**8)
    G = (-4*P*m*m, 4*Q*m**4, -4*S*m**6, 4*m**8, 0)
    H = max(abs(x) for x in F+G)
    assert H<=21*q**24
    return F,G,H


def verify_all(existing_json: Path):
    rows=json.loads(existing_json.read_text())['rows']
    assert len(rows)==97
    max_log_slack=0
    for row in rows:
        q=row['q']
        m,rr=parameter(q)
        F,G,H=quartic_coefficients(q)
        assert m==row['m'] and list(rr)==row['roots']
        g=math.gcd(*(abs(x) for x in F+G))
        assert [z//g for z in F]==row['numerator']
        assert [z//g for z in G]==row['denominator']
        c4=row['C4']
        assert c4 <=40320*H**7
        assert row['height_upper'] <= CONST*q**47
        assert row['height_upper']**6*math.prod(
            max(ri*ri,abs(m*m-ri*ri)) for ri in rr
        ) <= CUT_CONST*q**300
    # The constants satisfy the required integer inequalities exactly.
    assert 16**15*40320**5<=192**18
    assert CONST==192*21*21
    assert CUT_CONST==368501202188674264398198472704
    print('UNIVERSAL PASS: all 97 exact q=4..100 models lie below',
          'H(w)<=84672*q^47 and |A| cutoff <=84672^6*q^300')
    for q in [4,5,7,13,23,83,101,1000,10**6]:
        m,rr=parameter(q)
        F,G,H=quartic_coefficients(q)
        print('q',q,'m',m,'max_quartic_coeff_digits',len(str(H)),
              'B_digits',len(str(CONST*q**47)),
              'twist_cutoff_digits',len(str(CUT_CONST*q**300)))

if __name__=='__main__':
    verify_all(Path(sys.argv[1]) if len(sys.argv)>1 else
               Path(__file__).resolve().parent/'height_oracle_4_100.json')