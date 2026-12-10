"""Exhaustive independent finite-height controls for the general split-curve solver."""
import math
import random
import unittest
from itertools import combinations
from generic_split_sieve import SplitCurve,best_pair,bad_primes,enumerate_points,from_integer_roots


def direct(curve,B):
    out=[]
    for b in range(1,B+1):
        for a in range(-B,B+1):
            if math.gcd(a,b)!=1:continue
            factors=[u*a+v*b for u,v in curve.forms]
            if not all(factors):continue
            N=curve.A*math.prod(factors)
            if N<0:continue
            y=math.isqrt(N)
            if y*y==N:out.append((a,b,y))
    return sorted(out)


class ExactFactorSieveTests(unittest.TestCase):
    def test_nonbranch_positive_control(self):
        c=from_integer_roots(6,[-6,-5,-1,1,5,6])
        points=enumerate_points(c,20)
        self.assertEqual(points,direct(c,20))
        self.assertIn((3,1,144),points)
        self.assertIn((-3,1,144),points)

    def test_arbitrary_signed_root_sets(self):
        rng=random.Random(20261210)
        tested=0
        for degree in (4,6,8):
            for _ in range(10):
                roots=sorted(rng.sample(range(-9,10),degree))
                A=rng.choice([-7,-3,-2,1,2,3,5,6])
                c=from_integer_roots(A,roots)
                B=9 if degree==8 else 13
                points=direct(c,B)
                self.assertEqual(enumerate_points(c,B),points)
                tested+=1
        print('PASS',tested,'arbitrary even-degree root configurations against direct complete search')

    def test_nonmonic_primitive_forms(self):
        forms=((2,1),(3,-2),(-1,4),(1,3),(4,-1),(-3,-1))
        self.assertTrue(all(math.gcd(*v)==1 for v in forms))
        self.assertTrue(all(a*d-b*c for (a,b),(c,d) in combinations(forms,2)))
        for A in (-5,-1,1,3,6):
            c=SplitCurve(A,forms)
            B=12
            self.assertEqual(enumerate_points(c,B),direct(c,B))
            self.assertEqual(enumerate_points(c,B,pair=(0,4)),direct(c,B))

    def test_all_independent_pair_choices(self):
        c=from_integer_roots(6,[-6,-5,-1,1,5,6])
        known=direct(c,11)
        for pair in combinations(range(6),2):
            self.assertEqual(enumerate_points(c,11,pair),known,pair)

    def test_bad_inputs_fail_closed(self):
        with self.assertRaises(ValueError):SplitCurve(0,((1,1),(1,2),(1,3),(1,4)))
        with self.assertRaises(ValueError):SplitCurve(1,((1,0),(1,1),(1,2)))
        with self.assertRaises(ValueError):SplitCurve(1,((1,0),(2,0),(1,2),(1,3)))
        with self.assertRaises(ValueError):SplitCurve(1,((1,0),(1,0),(1,2),(1,3)))
        with self.assertRaises(ValueError):enumerate_points(from_integer_roots(2,[-2,-1,1,2]),0)
        with self.assertRaises(ValueError):enumerate_points(from_integer_roots(2,[-2,-1,1,2]),9,(3,4))


if __name__=='__main__':unittest.main(verbosity=2)
