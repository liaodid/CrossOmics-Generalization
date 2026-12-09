import unittest
import numpy as np
from expansion_ridge import ridge_models

class ExpansionRidgeTests(unittest.TestCase):
    def test_both_solvers_match_independent_centered_solution(self):
        rng=np.random.default_rng(17)
        for n,p in [(8,13),(31,5)]:
            x=rng.normal(size=(n,p))+3;y=rng.normal(size=(n,4))-2
            xc=x-x.mean(0);yc=y-y.mean(0)
            for solver in ['primal','dual']:
                for alpha,b,intercept in ridge_models(x,y,[.1,100],solver=solver):
                    expected=np.linalg.solve(xc.T@xc+alpha*np.eye(p),xc.T@yc)
                    np.testing.assert_allclose(b,expected,atol=1e-10)
                    np.testing.assert_allclose(intercept,y.mean(0)-x.mean(0)@expected,atol=1e-10)

    def test_chunked_rows_and_constant_design(self):
        rng=np.random.default_rng(3);x=rng.normal(size=(43,6));x[:,0]=1
        y=rng.normal(size=(43,3));rows=np.array([0,2,5,9,10,12,14,17,18,20,28,30,41])
        fit=list(ridge_models(x,y,[1],rows=rows,solver='primal',chunk=4))[0]
        ref=list(ridge_models(x[rows],y[rows],[1],solver='dual'))[0]
        np.testing.assert_allclose(fit[1],ref[1],atol=1e-10)
        np.testing.assert_allclose(fit[2],ref[2],atol=1e-10)

if __name__=='__main__':unittest.main()
