import unittest
from fractions import Fraction as F
from random import Random
from recognize_projective_sextic import detect,Mapply
from recognize_s3 import modular_t

class ProjectiveTests(unittest.TestCase):
    def test_base_models(self):
        for rr,q in [((60,35,3),4),((15,6,1),5),((42,10,3),7),((273,28,15),13),((1518,78,55),23)]:
            es=sorted([F(s)*r for r in rr for s in (-1,1)])
            D=detect(es,1)
            self.assertTrue(D['recognized'])
            self.assertTrue(any(F(z['modular_t'])==modular_t(q) or
                                F(z['modular_t'])*modular_t(q)==729 for z in D['S3_even_charts']))
    def test_arbitrary_mobius_changes(self):
        rng=Random(20261210)
        cases=0
        for _ in range(40):
            q=rng.randint(4,24); m=F(rng.randint(1,20))
            rr=(m*q,m*F(q+3,q-1),m*F(q-3,q+1))
            es=[F(s)*r for r in rr for s in (-1,1)]
            a,b,c,d=[rng.randint(-10,10) for _ in range(4)]
            if a*d-b*c==0 or any(c*e+d==0 for e in es):continue
            Mt=(a,b,c,d)
            newroots=[Mapply(Mt,x) for x in es]
            # Algebraic transformation of monic split sextic.
            A0=F(7)
            newA=A0
            for x in es:newA*=c*x+d
            D=detect(newroots,newA)
            self.assertTrue(D['recognized'],(q,Mt))
            self.assertTrue(any(F(z['modular_t'])==modular_t(q) or
                                F(z['modular_t'])*modular_t(q)==729 for z in D['S3_even_charts']))
            cases+=1
        self.assertGreaterEqual(cases,32)
    def test_negative_model(self):
        self.assertFalse(detect([1,2,4,7,9,12],1)['recognized'])

if __name__=='__main__':unittest.main()