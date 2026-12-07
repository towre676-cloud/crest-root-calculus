"""Compute both rotation-centre invariant Jacobians on the six archived rank-two controls."""
import argparse
import json
from itertools import product
import sys
from fractions import Fraction
from math import isqrt, lcm
from pathlib import Path


def run(archive):
    sys.path.insert(0, str(archive.resolve()))
    from basis_witnesses import POINTS, card, coeff, elliptic_roots, logu, mod, sf, times, vp, prime_factors
    from norm_local import Local

    for s, d, c, p in ((3, 2, 1, 13), (3, 2, -2, 13), (5, 2, -2, 13),
                       (3, 13, 1, 19), (5, 13, -13, 19), (7, 13, 1, 19), (5, 13, -13, 31)):
        E = tuple(sorted(elliptic_roots(s, c)))
        ct = sf(c*d)
        Et = tuple(sorted(elliptic_roots(s, ct)))
        a, b, _ = coeff(E)
        lam = isqrt(Fraction(c*d, ct).numerator)
        assert lam*lam*ct == c*d
        # The basis multiple may differ from the [24] used by the quotient functions.
        # At both fixed tubes, [3] kills the reduction of each elliptic projection.
        m_basis = lcm(24, card(E, p), card(Et, p))
        assert m_basis % p
        basis = []
        for i, tw, curve in ((0, c, E), (1, ct, Et)):
            x, den, y = POINTS[s, tw][0]
            X, Y = times((Fraction(x, den**2), Fraction(y, den**3)), m_basis, curve)
            if i:
                X, Y = X*lam**2/d, Y*lam**3/d**2
            mult = d if i else 1
            assert Y*Y*mult == (X-E[0])*(X-E[1])*(X-E[2])
            bad_product = 2*(E[0]-E[1])*(E[0]-E[2])*(E[1]-E[2])
            for q in prime_factors(abs(bad_product)):
                assert vp(X, q)<0 or vp(3*X*X+2*a*X+b, q)==0 or vp(4*Y*Y*mult, q)==0
            t = -X/(Y*mult)
            assert vp(t,p)>=1
            z = (mod(t,p**6)+mod(Fraction(a,3)*t**3*mult,p**6)) % p**6
            assert z % p == 0
            z4 = pow(z,4,p**6)*mult**2
            H = (2*logu(abs(X.numerator),p)+mod(Fraction(b,3),p**6)*z4) % p**5
            assert H % p == 0
            basis.append(dict(height=H,log_over_p=z//p))
        if any(v["log_over_p"]%p == 0 for v in basis):
            print((s,d,c),p,"singular normalized log lattice",(basis[0]["log_over_p"]%p,basis[1]["log_over_p"]%p))
            continue
        local = Local(dict(key=[s,d,c],p=p,basis=basis))
        for u in range(p):
            if (u*u-u+1)%p:
                continue
            alpha=u
            for _ in range(3):
                alpha=(alpha-(alpha*alpha-alpha+1)*pow(2*alpha-1,-1,p**6))%p**6
            assert (alpha*alpha-alpha+1)%p**6 == 0
            zero = local.fun((alpha,0))
            assert zero==(0,0)
            def sample(x,y):
                vals=local.fun((alpha+p*x,p*y))
                assert all(v%p==0 for v in vals)
                return tuple(v//p%p for v in vals)
            positive,negative,D=sample(1,0),sample(-1,0),sample(0,1)
            A=tuple((h-k)*pow(2,-1,p)%p for h,k in zip(positive,negative))
            C=tuple((h+k)*pow(2,-1,p)%p for h,k in zip(positive,negative))
            assert A == (-2*24**2*alpha%p,2*24**2*(1-alpha)%p)
            eig=alpha*alpha%p
            for v,scale in ((A,eig),(C,eig*eig),(D,eig*eig)):
                assert ((v[1]-v[0])%p,(-v[0])%p)==tuple(scale*h%p for h in v)
            # Independent first-digit calculation from the pulled-back differential.
            # z'_0=m(1-2v)/(2w) and z'_i=eig^i z'_0 at the rotation centre.
            # In an invariant ordinate branch, the Y direction uses the twist
            # height; in an anti-invariant branch the roles reverse.
            ordinate_square=-c*(s*s-s+1)**3 % p
            idx = 0 if pow(ordinate_square,(p-1)//2,p)==1 else 1
            w0 = next(j for j in range(1,p) if j*j*(d if idx else 1)%p==ordinate_square)
            dz=24*(1-2*u)*pow(2*w0,-1,p)%p
            dz_x = dz*pow(d,-1,p)%p if idx else dz
            dz_y = dz
            def expected_quadratic(character,derivative):
                w=basis[character]
                scalar=-(w["height"]//p)*(derivative*pow(w["log_over_p"],-1,p))**2
                return tuple(scalar*(pow(eig,2*i,p)-1)%p for i in (1,2))
            assert C == expected_quadratic(idx,dz_x)
            assert D == expected_quadratic(1-idx,dz_y)
            det=(A[0]*D[1]-A[1]*D[0])%p
            assert bool(det)==any(D)
            for x in range(p):
                for y in range(p):
                    assert sample(x,y)==tuple((h*x+k*x*x+j*y*y)%p for h,k,j in zip(A,C,D))
            if d == 13 and s in (3, 5):
                # These three paths are permuted by rotation, and all are included.
                for idx in range(3):
                    rec=json.loads((archive / f"full_content_{s}_{d}_{c}_{idx}.json").read_text())
                    places=rec["contents"]
                    assert rec["key"]==[s,d,c]
                    targets=set()
                    for choices in product(*(q["patterns"] for q in places)):
                        # Distinct exact exponents can collide in this screen. Only test
                        # whether ANY right-hand side has a square B modulo p.
                        t=tuple(sum(q["f"]*(co[j]-co[0])*logu(q["q"],p)
                                    for q,co in zip(places,choices))//p%p for j in (1,2))
                        targets.add(t)
                    candidates=[(x,B0) for x in range(p) for B0 in range(p)
                                if tuple((h*x+k*x*x+j*B0)%p for h,k,j in zip(A,C,D)) in targets]
                    squares={y*y%p for y in range(p)}
                    admissible=[b0 for x,b0 in candidates if b0 in squares]
                    if (s,d,c,p)==(5,13,-13,31):
                        assert len(targets)==len(candidates)==1 and not admissible
                        print("  p31",u,"path",idx,"target",sorted(targets),
                              "(X,B)",candidates,"B nonsquare",flush=True)
                    else:
                        print("  path",idx,"distinct reduced RHS",len(targets),"admissible B",admissible,flush=True)
            print((s,d,c),p,"basis multiple",m_basis,"alpha",u,"A,C,D",A,C,D,"det",det,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path,help="Directory of recovered Pass VII sources")
    run(parser.parse_args().archive)
