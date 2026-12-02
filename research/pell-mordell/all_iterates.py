"""Complete rational census across all positive Pell iterates for fixed twists."""
import argparse
from functools import lru_cache
import json
import os
from fractions import Fraction
from math import gcd
from pell_fibres import BASE, census, first_term, square_in_field, nonzero_fraction

# A failing congruence is an exact exclusion. Passing every test only schedules a Thue solve.
MODULI = (16, 3, 5, 7, 9, 11, 13, 17, 19, 23, 29, 31, 41, 73, 97)


def squarefree_divisors(primes):
    divisors = [1]
    for p in primes:
        divisors += [p*t for t in divisors]
    return sorted(divisors)


@lru_cache(maxsize=None)
def fourth_powers(m):
    return frozenset(pow(t, 4, m) for t in range(m))


def local_obstruction(a, b, rhs):
    for m in MODULI:
        fourths = fourth_powers(m)
        left = {a*a*t % m for t in fourths}
        if all((rhs + 2*b*b*t) % m not in left for t in fourths):
            return m
    return None


def orbit_index(h, k, numerator, denominator):
    # Every seed enters the nonnegative cone after one step, including (-1,1).
    p, q = h + 2*k, h + k
    n = 1
    while p <= numerator and q <= denominator:
        if (p, q) == (numerator, denominator):
            return n
        p, q = p + 2*q, p + q
        n += 1
    return None


def complete_census(d, e, field="Q"):
    from cypari2 import Pari
    d, e = Fraction(d), Fraction(e)
    if field not in ("Q", "Qi"):
        raise ValueError("field must be Q or Qi")
    if not d or not e:
        raise ValueError("Both twists must be nonzero.")
    pari = Pari()
    stack_limit = int(os.environ.get("PELL_PARI_STACK_MAX", "2000000000"))
    pari.allocatemem(32_000_000, stack_limit, silent=True)
    # An uncertified factorization must never serve as a completeness input.
    twist_product = abs(e.numerator) * e.denominator
    factorization = pari.factorint(twist_product)
    support, reconstruction = [], 1
    for row in range(factorization.nrows()):
        p, exponent = int(factorization[row, 0]), int(factorization[row, 1])
        if not pari.isprime(p):
            raise ArithmeticError("Twist factorization contains an unproved prime.")
        reconstruction *= p**exponent
        if exponent % 2:
            support.append(p)
    if reconstruction != twist_product:
        raise ArithmeticError("Twist factorization failed its product check.")

    seeds_by_rhs = {}
    for x, _ in BASE:
        order, unit = first_term(x)
        if order % 2 == 0 and not square_in_field(unit/d,field):
            continue
        h, k = (1, 0) if x is None else (x.numerator, x.denominator)
        c = h*h - 2*k*k
        for sign in (-1, 1):
            seeds_by_rhs.setdefault(sign*c, []).append((h, k, sign))

    # The only denominator-zero case is the first iterate of [-1:1].
    indices = {1}
    exclusions, jobs = [], []
    for a in squarefree_divisors(sorted({2, 5, *support})):
        for b in squarefree_divisors(support):
            if gcd(a,b) != 1:
                continue
            tnf = None
            for rhs, seeds in sorted(seeds_by_rhs.items()):
                modulus = local_obstruction(a, b, rhs)
                if modulus is not None:
                    exclusions.append(dict(a=a,b=b,rhs=rhs,modulus=modulus))
                    continue
                if tnf is None:
                    polynomial = pari('x')**4 - 2*(a*b)**2
                    tnf = pari.thueinit(polynomial, 1)
                solutions = pari.thue(tnf, rhs*a*a)
                candidates = set()
                for raw_u, raw_v in solutions:
                    U, v = abs(int(raw_u)), abs(int(raw_v))
                    if U**4-2*(a*b)**2*v**4 != rhs*a*a:
                        raise ArithmeticError("Thue solution failed exact substitution.")
                    if not U or not v or U % a:
                        continue
                    p, q = a*(U//a)**2, b*v*v
                    if gcd(p,q) != 1:
                        continue
                    for h, k, sign in seeds:
                        n = orbit_index(h,k,p,q)
                        if n is not None and (-1)**n == sign:
                            candidates.add(n)
                indices.update(candidates)
                jobs.append(dict(a=a,b=b,rhs=rhs,integer_solutions=len(solutions),
                                 candidate_indices=sorted(candidates)))
    occupied = []
    for n in sorted(indices):
        result = census(n,d,e,field,use_theorem=False)
        if result["point_count"]:
            occupied.append(result)
    return dict(field=field,d=str(d),e=str(e),all_positive_indices_complete=True,
                pari_version=str(pari('version()')),thueinit_flag=1,
                modular_exclusions=exclusions,thue_jobs=jobs,
                occupied=occupied)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--d",type=nonzero_fraction,default=Fraction(1))
    parser.add_argument("--e",type=nonzero_fraction,default=Fraction(1))
    parser.add_argument("--field",choices=["Q","Qi"],default="Q")
    args = parser.parse_args()
    print(json.dumps(complete_census(args.d,args.e,args.field),indent=2))
