"""Fast independent validation of the rank-zero quotient for seed 2.

Use exact PARI conductor, root number and Fourier coefficients with Arb
real balls. The weight-two functional equation supplies the central series.
"""
from cypari2 import Pari
from flint import arb, ctx

from rational14 import ROOTS, cover


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    _, _, _, _, orders = cover()
    assert ROOTS == (0, 74115, 3404715)
    assert (11,16) in orders and (17,20) in orders
    pari = Pari()
    pari.allocatemem(64000000,silent=True)
    _, a, b = ROOTS
    curve = pari.ellinit([0, -a-b, 0, a*b, 0])
    conductor = int(pari.ellglobalred(curve)[0])
    assert conductor == 1218999600 and int(pari.ellrootno(curve)) == 1
    ctx.prec = 128
    q = (-2*arb.pi()/arb(conductor).sqrt()).exp()
    length = 100000
    coefficients = pari.ellan(curve,length)
    total = arb(0)
    for n in range(length,0,-1):
        total = total*q + arb(int(coefficients[n-1]))/n
    partial = 2*q*total
    # |a_n| <= tau(n)*sqrt(n) <= 2n, including at bad primes.
    tail = 4*q**(length+1)/(1-q)
    assert partial-tail > arb("3.5057") and partial+tail < arb("3.5065")
    print("N =",conductor,"root number +1, partial sum",partial,"absolute tail <=",tail)
    print("3.5057 < L(E,1) < 3.5065")


if __name__=="__main__":
    main()
