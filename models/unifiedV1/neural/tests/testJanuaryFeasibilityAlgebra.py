"""Independent synthetic algebra checks; does NOT implement/evaluate the encoder."""
import unittest
import numpy as np

def factors(X,V,D,Q,G,h):
    A=D*V/((V+h*Q+G)*(h*Q+G))
    B=X*Q/((V+G)*(V+h*Q+G))
    return A,B

def direct_modulation(X,V,D,Q,G,g,eta):
    high=(X+g*D)/(V+g*eta*Q+G)-X/(V+G)
    low=g*D/(g*eta*Q+G)
    return high-low

class AlgebraTests(unittest.TestCase):
    def setUp(self):
        q=np.arange(1,37).reshape((2,3,2,3),order="F")/36
        self.X=.7*(.1+q)*.32**2+.3*(.25+q)*.32
        self.V=.7*(.2+q/2)*.32**2+.3*(.1+q/3)*.32
        self.D=np.zeros_like(q); self.D[:,:,:,0]=.4+np.arange(1,13).reshape((2,3,2),order="F")/12
        self.Q=.1+q/4; self.G=.2
    def test_identity_against_matched_population_differences(self):
        for g in (0,.05,.7):
            for eta in (0,6.136,10):
                A,B=factors(self.X,self.V,self.D,self.Q,self.G,g*eta)
                np.testing.assert_allclose(-g*A-g*eta*B,direct_modulation(self.X,self.V,self.D,self.Q,self.G,g,eta),rtol=0,atol=1e-13)
    def test_net_sign_and_exact_zero_gain(self):
        for g in np.linspace(0,.7,11):
            for eta in np.linspace(0,10,11):
                A,B=factors(self.X,self.V,self.D,self.Q,self.G,g*eta)
                M=-g*A-g*eta*B
                self.assertTrue(np.all(M<=0))
                self.assertEqual(float(M.mean()),0) if g==0 else self.assertLess(float(M.mean()),0)
    def test_eta_zero_orientation_count_identity(self):
        A,B=factors(self.X,self.V,self.D,self.Q,self.G,0)
        M=-.7*A
        self.assertAlmostEqual(float(M[:,:,:,0].mean()-M[:,:,:,2].mean()),3*float(M.mean()),places=13)
    def test_monotonic_interval_bound(self):
        for lo,hi in zip(np.linspace(0,7,20)[:-1],np.linspace(0,7,20)[1:]):
            Ahi,Bhi=factors(self.X,self.V,self.D,self.Q,self.G,hi)
            Alo,Blo=factors(self.X,self.V,self.D,self.Q,self.G,lo)
            a=Ahi[:,:,:,0].mean()-Alo[:,:,:,2].mean()
            b=Bhi[:,:,:,0].mean()-Blo[:,:,:,2].mean()
            lower=a+10*min(b,0)
            for h in (lo,(lo+hi)/2,hi):
                A,B=factors(self.X,self.V,self.D,self.Q,self.G,h)
                for eta in (h/.7,10):
                    H=A[:,:,:,0].mean()-A[:,:,:,2].mean()+eta*(B[:,:,:,0].mean()-B[:,:,:,2].mean())
                    self.assertGreaterEqual(float(H),float(lower)-1e-13)
    def test_shared_normalization_counterexample(self):
        X=np.array([.1,2.6]); V=np.ones(2); D=np.array([1.,0]); Q=np.ones(2)
        A,B=factors(X,V,D,Q,1,1); M=-.1*A-B
        self.assertLess(float(M.mean()),0)
        self.assertGreater(float(M[0]-M[1]),0)

if __name__=="__main__": unittest.main(verbosity=2)
