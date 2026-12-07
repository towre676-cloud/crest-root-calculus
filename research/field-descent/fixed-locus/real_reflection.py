"""Exact denominator and squareclass obstructions on the shape-5 trace-one path."""
from itertools import combinations


CLASSES = (5,5,1,5,5,1)
FORMS = ((1,-5),(1,4),(5,-1),(4,-5),(4,1),(5,-4))


def possible_parameters(prime, modulus):
    # O_K = Z[theta], theta^2 = theta+3. This includes split and ramified primes.
    def multiply(x,y):
        a,b = x
        c,d = y
        return ((a*c+3*b*d)%modulus, (a*d+b*c+b*d)%modulus)

    squares = {multiply((i,j),(i,j)) for i in range(modulus) for j in range(modulus)}

    def admissible(a,b):
        # v=(b+a*sqrt(13))/(2b) in projective coordinates.
        u,v,w = b-a, 2*a, 2*b
        if prime == 2 and u%2 == v%2 == w%2 == 0:
            u,v,w = u//2,v//2,w//2
        values = [((m*u+n*w)*h%modulus, m*v*h%modulus)
                  for (m,n),h in zip(FORMS,CLASSES)]
        return all(multiply(x,y) in squares for x,y in combinations(values,2))

    # At 2 an extra parameter digit permits the simultaneous division.
    m = 2*modulus if prime == 2 else modulus
    cells = [(a,1) for a in range(m)] + [(1,b) for b in range(0,m,prime)]
    return [(a,b) for a,b in cells if admissible(a,b)]


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for q,n,divisor in [(2,32,8),(5,25,5),(13,169,13),(17,289,17)]:
        allowed = possible_parameters(q,n)
        expected = [(1,b) for b in range(0,2*n if q==2 else n,divisor)]
        assert allowed == expected
        print('prime',q,'modulus',n,'surviving parameter cells',len(allowed),
              'denominator multiple of',divisor)

    from cypari2 import Pari
    pari = Pari()
    t = pari('x')
    A = (13*t*t-81)*(325*t*t-9)*(208*t*t-36)
    bound = 1_000_000
    for twist in (1,13):
        assert len(pari.hyperellratpoints(twist*A,[bound,bound])) == 0
    print('both twists: zero affine rational parameters to height',bound)


if __name__ == '__main__':
    main()
