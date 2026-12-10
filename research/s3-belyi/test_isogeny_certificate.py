import unittest
from fractions import Fraction as F
from random import Random
from s3_isogeny_certificate import checked_curve_certificate

class IsoTests(unittest.TestCase):
    def test_origins(self):
        expected={(273,28,15):-1323,(1518,78,55):-13068}
        for rr,rx in expected.items():
            for A in (-85,330,2210):
                c=checked_curve_certificate(rr,A)
                self.assertEqual(F(c['forward_three_kernel_x']),rx*A)
    def test_97_integer_q_and_random_signed_twists(self):
        rng=Random(20261210)
        for q in range(4,101):
            m=F(rng.randint(1,500),rng.randint(1,30))
            roots=(m*q,m*F(q+3,q-1),m*F(q-3,q+1))
            A=F(rng.choice((-1,1))*rng.randrange(1,1000))
            c=checked_curve_certificate(roots,A)
            self.assertTrue(c['all_fraction_identities_checked'])
            self.assertEqual(c['square_to_Jacobian_degree'],12)

if __name__=='__main__':unittest.main()