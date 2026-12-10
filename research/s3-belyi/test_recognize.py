import unittest
from fractions import Fraction as F
from random import Random
from recognize_s3 import canonical_q_from_positive_roots,fricke,modular_t,recognize, recover_ordered, invariant_j_pair,cubic_identity


def roots(q,m=1):
    q=F(q);m=F(m)
    return (m*q,m*(q+3)/(q-1),m*(q-3)/(q+1))

class RecognizerTests(unittest.TestCase):
    def test_all_97_integer_shapes(self):
        for q in range(4,101):
            m=(q**2-1)//4 if q%2 else (q**2-1)
            # m chosen merely as positive rational scale
            rr=roots(q,m)
            self.assertEqual(canonical_q_from_positive_roots(rr)[0],q)
            self.assertEqual(canonical_q_from_positive_roots(rr)[1],m)
            wit=recognize(rr)
            self.assertTrue(wit)
    def test_rational_shapes_and_scaling(self):
        rng=Random(20261210)
        for _ in range(150):
            q=F(rng.randint(4,123),rng.randint(1,3))
            if q<=3: continue
            m=F(rng.randint(1,150),rng.randint(1,31))
            rr=roots(q,m)
            self.assertEqual(canonical_q_from_positive_roots(rr),(q,m))
            self.assertEqual(modular_t(q)*modular_t(fricke(q)),729)
    def test_generic_negative_examples(self):
        rng=Random(271828)
        excluded=0
        for _ in range(500):
            rr=rng.sample(range(1,200),3)
            if cubic_identity(*sorted(rr,reverse=True))==0:continue
            self.assertIsNone(canonical_q_from_positive_roots(rr))
            excluded+=1
        self.assertGreater(excluded,475)
    def test_three_integer_fricke_pairs(self):
        integer={q:int(fricke(q)) for q in range(4,101) if fricke(q).denominator==1}
        self.assertEqual(integer,{4:15,5:9,6:7,7:6,9:5,15:4})
        labels={frozenset(invariant_j_pair(q)) for q in range(4,101)}
        self.assertEqual(len(labels),94)

if __name__=='__main__':unittest.main()