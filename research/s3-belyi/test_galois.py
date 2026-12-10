import unittest
from fractions import Fraction as F
from galois_specialization import group,frobenius
from recognize_s3 import modular_t

class GaloisTests(unittest.TestCase):
    def test_each_group(self):
        self.assertEqual(group(F(784,225))['group'],'trivial')
        self.assertEqual(group(F(98))['group'],'C2')
        self.assertEqual(group(F(1))['group'],'C3')
        self.assertEqual(group(F(2))['group'],'S3')
    def test_many_specializations(self):
        for t in range(-40,101):
            if t not in (-27,0):
                c=group(t)
                self.assertEqual(sum(c['sextic_factor_degrees']),6)
        for q in range(4,101):
            self.assertEqual(group(modular_t(q))['group'],'trivial')
    def test_frobenius(self):
        for t in (1,2,98,F(784,225)):
            for p in (7,11,13,17,19,23,29,31,37):
                try:z=frobenius(t,p)
                except ValueError:continue
                self.assertEqual(sum(z['sextic']),6)
                self.assertIn(z['sextic'],([2,2,2],[3,3],[1]*6))

if __name__=='__main__':unittest.main()