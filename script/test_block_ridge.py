import unittest
import numpy as np
from block_ridge import block_grid

class BlockTests(unittest.TestCase):
    def test_matches_independent_penalized_equations_and_macro_validation(self):
        rng=np.random.default_rng(21)
        x=rng.normal(size=(37,11))+2;x[:,1]=1
        y=rng.normal(size=(37,4))-3
        tr=np.arange(23);va=np.arange(23,37);groups=np.array(['a']*3+['b']*11)
        sc=np.array([0,1,3]);a=[.1,10];d=[1,100]
        fits=list(block_grid(x,y,tr,va,groups,sc,a,d))
        for state_alpha,drug_alpha,b,inter,score in fits:
            active=sc if drug_alpha is None else np.arange(11)
            z=x[tr][:,active];xc=z-z.mean(0);yc=y[tr]-y[tr].mean(0)
            penalties=np.array([state_alpha if k in sc else drug_alpha for k in active])
            bb=np.linalg.solve(xc.T@xc+np.diag(penalties),xc.T@yc)
            expected=np.zeros_like(b);expected[active]=bb
            np.testing.assert_allclose(b,expected,atol=1e-9)
            np.testing.assert_allclose(inter,y[tr].mean(0)-x[tr].mean(0)@expected,atol=1e-9)
            mse=((y[va]-x[va]@b-inter)**2).mean(1)
            target=np.mean([mse[groups==g].mean() for g in np.unique(groups)])
            self.assertAlmostEqual(score,target,places=10)

if __name__=='__main__':unittest.main()
