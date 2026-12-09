import unittest
import numpy as np
from perturbation_linear_baselines import split_drugs,response_metrics,ridge_solutions

class BaselineTests(unittest.TestCase):
    def test_all_replicates_of_drug_stay_together(self):
        groups=np.repeat(np.array(list('abcdefghij')),3)
        splits=split_drugs(groups,12)
        for g in np.unique(groups):self.assertEqual(len(set(splits[groups==g])),1)
        self.assertEqual(set(splits),{'train','validation','test'})
    def test_missing_label_and_zero_effect_correlation(self):
        c=np.array([[1.,2.,3.],[1.,2.,3.]])
        t=np.array([[2.,np.nan,5.],[1.,2.,3.]])
        p=np.array([[2.,999.,5.],[1.,2.,3.]])
        m=response_metrics(t,c,p)
        np.testing.assert_allclose(m.delta_mse,0)
        self.assertEqual(m.n_observed.tolist(),[2,3])
        self.assertTrue(np.isnan(m.delta_pearson.iloc[1]))
        no=response_metrics(t,c,c)
        self.assertAlmostEqual(no.delta_mse.iloc[0],2.5)
        self.assertTrue(no.delta_pearson.isna().all())
    def test_ridge_matches_primal_intercept_solution(self):
        rng=np.random.default_rng(1);x=rng.normal(size=(8,4));y=rng.normal(size=(8,3));xt=rng.normal(size=(3,4))
        predictions,_=ridge_solutions(x,y,xt,[1.,10.])
        for a,p in zip([1.,10.],predictions):
            xc=x-x.mean(0)
            expected=(xt-x.mean(0))@np.linalg.solve(xc.T@xc+a*np.eye(4),xc.T@(y-y.mean(0)))+y.mean(0)
            np.testing.assert_allclose(p,expected,atol=1e-10)

if __name__=='__main__':unittest.main()
