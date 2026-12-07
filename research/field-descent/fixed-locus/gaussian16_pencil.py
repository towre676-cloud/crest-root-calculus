"""Three common rank-zero quotient constraints for the Gaussian shape-16 residual paths."""
from fractions import Fraction
from math import isqrt, prod

from cypari2 import Pari


FORMS = [(1,-16), (1,15), (16,-1), (15,-16), (15,1), (16,-15)]
MASKS = ((0,0,0,1,1,0), (1,0,1,0,0,0), (1,0,1,1,1,0))
MAPS = (((0,1,2,5), 1), ((0,2,3,4), -1), ((1,3,4,5), -1))


def constraints(pari, norm, trace, indices, sign):
    # All path contributions at these index sets have squareclass 1.
    assert all(sum(path[j] for j in indices) % 2 == 0 for path in MASKS)
    a,b = FORMS[indices[0]]
    other = [FORMS[j] for j in indices[1:]]
    dets = [a*d-b*c for c,d in other]
    scale = sign*a*prod(dets)
    roots = [-scale*c//det for (c,_),det in zip(other,dets)]
    x = pari("x")
    cubic = prod(x-root for root in roots)
    A,B,C = [cubic.polcoef(i) for i in (2,1,0)]
    curve = pari.ellinit([0,A,0,B,C])
    assert list(pari.ellrank(curve)[:2]) == [0,0]
    order, orders, generators = pari.elltors(curve)
    torsion = [[0]]
    for n, generator in zip(orders, generators):
        torsion = [pari.elladd(curve, point, pari.ellmul(curve, generator, i))
                   for point in torsion for i in range(int(n))]
    assert len({str(point) for point in torsion}) == int(order) == 8
    # Kummer abscissae scale/(av+b) and scale/(a*bar(v)+b).
    denom = a*a*norm+a*b*trace+b*b
    sum_num = scale*(a*trace+2*b)
    product_num = scale**2
    equations = []
    seen = set()
    for point in torsion:
        if len(point) == 1:
            continue
        h,k = point
        if str(h) in seen:
            continue
        seen.add(str(h))
        H = product_num-h*sum_num-(B+2*A*h+2*h*h)*denom
        equations.append(H**2 - 4*k*k*denom*(sum_num+(A+h)*denom) if k else H)
    assert len(equations) == 5
    return equations


def rational_roots(pari, polynomial, variable):
    assert polynomial != 0, "zero polynomial requires a separate dimension check"
    factors, _ = pari.factor(polynomial)
    return [-f.polcoef(0)/f.polcoef(1) for f in factors if f.poldegree(variable)==1]


def main():
    pari = Pari()
    # x has higher variable priority than z. Eliminate x (norm) first.
    norm, trace = pari("x"), pari("z")
    charts = [constraints(pari, norm, trace, indices, sign) for indices,sign in MAPS]
    candidates = set()
    for first in charts[0]:
        for second in charts[1]:
            resultant = first.polresultant(second, norm)
            for t in rational_roots(pari, resultant, trace):
                specialized = pari.gcd(first.subst(trace,t), second.subst(trace,t))
                for n in rational_roots(pari,specialized,norm):
                    if all(any(f.subst(norm,n).subst(trace,t)==0 for f in chart) for chart in charts):
                        candidates.add((Fraction(str(t)), Fraction(str(n))))
    discriminants = {t*t-4*n for t,n in candidates}
    assert len(candidates)==7 and discriminants=={
        Fraction(-3),Fraction(145,209),Fraction(289,225),Fraction(30305,256),Fraction(65025,256)}
    # t^2-4n=-4 Im(v)^2 for a nonrational Gaussian v with rational Im(v).
    for disc in discriminants:
        if disc < 0:
            assert isqrt(-disc.numerator)**2 != -disc.numerator or isqrt(disc.denominator)**2 != disc.denominator
    print("Seven possible (trace,norm) pairs:", sorted(candidates))
    print("Discriminants:", sorted(discriminants))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
