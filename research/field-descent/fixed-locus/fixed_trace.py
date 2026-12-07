"""Check the rank-one trace exclusions at inert 19, 31 and 523 (cypari2)."""
from itertools import combinations
from math import prod

from cypari2 import Pari

pari = Pari()


def forms(s, a, b):
    return (a-s*b, a+(s-1)*b, s*a-b, (s-1)*a-s*b, (s-1)*a+b, s*a+(1-s)*b)


def sextic(s, c, a, b=1):
    return c * prod(forms(s, a, b))


def certificate(s, c, d, witness, expected_orders):
    roots = [c*(s*(s-1))**3, c*s**3, -c*(s-1)**3]
    D = -c*(s*(s-1))**2
    # The identity of polynomials of degree <= 6 certifies the quotient.
    for v in range(7):
        assert prod(D*v*(1-v)-e for e in roots) == D**2*sextic(s,c,v)
    coeff = [0, -sum(roots), 0, sum(a*b for a,b in combinations(roots,2)), -prod(roots)]
    E = pari.ellinit(coeff)
    lower, upper, _, _ = pari.ellrank(E)
    assert lower == upper == 1
    assert pari.elltors(E)[0] == 4 and pari.ellisoncurve(E,witness)
    assert pari.ellorder(E,witness) == 0

    # One nonzero 3-component mod 11 proves primitivity at 3 in rank one.
    assert E.disc() % 11 and int(pari.ellcard(E,11)) == 12
    order11 = int(pari.ellorder(pari.ellinit(coeff,11),witness))
    assert order11 % 3 == 0
    for q, order, w_order in expected_orders:
        assert pari.isprime(q) and q > 3 and q % 3 == 1
        assert E.disc() % q and pow(d%q,(q-1)//2,q) == q-1
        eq = pari.ellinit(coeff,q)
        assert int(pari.ellcard(eq)) == order
        assert int(pari.ellorder(eq,witness)) == w_order and w_order % 3
        alphas = [a for a in range(q) if (a*a-a+1)%q == 0]
        assert len(alphas) == 2
        for a in alphas:
            fibre = sextic(s,c,a) % q
            assert fibre == -c*(s*s-s+1)**3 % q
            assert fibre and pow(fibre,(q-1)//2,q) == 1
            ordinates = [w for w in range(q) if w*w%q == fibre]
            assert len(ordinates) == 2
            for w in ordinates:
                R = [D*a*(1-a)%q, D*w%q]
                assert R[0] == D % q and pari.ellisoncurve(eq,R)
                assert pari.ellorder(eq,R) == 3
                assert pari.ellorder(eq,pari.ellmul(eq,R,2)) == 3
            if s == 5:
                # Shape involution to (3,13,-13) interchanges these discs.
                assert (a+1)*pow(2*a-1,-1,q)%q == (1-a)%q
        print(s,d,c,'prime',q,'discs',alphas,'orders at 11, q',order11,w_order,
              'group at q',order,'fixed traces of order 3')


def field_at_157():
    q = 157
    assert pari.isprime(q) and 72**2-3 == 33*q
    assert sorted(a for a in range(q) if a*a%q==3) == [72,85]
    assert pow(2,(q-1)//2,q) == q-1
    t = pari('t')
    assert pari.Mod(1,q)*((t*t-2*72*t+1)*(t*t+2*72*t+1)-(t**4-10*t*t+1)) == 0
    print('157: two unramified degree-two places in Q(sqrt(2),sqrt(3))')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    field_at_157()
    for a in range(7):
        assert sextic(3,-13,a+1,2*a-1) == 13*sextic(5,1,a)
    certificate(5,1,13,[62,7938],[(19,24,4),(31,24,4)])
    certificate(16,-1,-1,[-115200,424972800],[(523,552,46)])
