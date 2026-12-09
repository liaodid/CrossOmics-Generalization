import unittest
import numpy as np
from chemcpa_crossomics import ranks, Standardizer, macro_mse, split_labels, torch_setup, make_response

class Contracts(unittest.TestCase):
    def test_ranks_ties_missing_and_monotonic_scale(self):
        a=np.array([[1.,1.,3.,np.nan]])
        np.testing.assert_allclose(ranks(a), [[-.5,-.5,1.,0.]])
        np.testing.assert_allclose(ranks(a),ranks(a*100+20))
    def test_scaling_uses_only_training_rows(self):
        s=Standardizer().fit(np.array([[1.,np.nan],[3.,4.]]))
        np.testing.assert_allclose(s.transform([[101.,np.nan]]),[[99.,0.]])
    def test_drugs_equal_weight_and_missing_labels_ignored(self):
        y=np.array([[0.,np.nan],[0.,0.],[0.,0.]])
        p=np.array([[2.,100.],[0.,0.],[0.,0.]])
        self.assertAlmostEqual(macro_mse(y,p,['a','b','b']),2.)
    def test_drug_groups_never_cross_splits(self):
        groups=np.repeat(np.arange(20).astype(str),3)
        labels=split_labels(groups,7)
        self.assertEqual(set(labels),{'train','validation','test'})
        for g in set(groups):self.assertEqual(len(set(labels[groups==g])),1)
    def test_nonfinite_prediction_is_not_silently_dropped(self):
        with self.assertRaises(ValueError):macro_mse(np.array([[1.,2.]]),np.array([[1.,np.nan]]),['a'])
    def test_actual_model_zero_dose_and_finite_backward(self):
        torch,upstream=torch_setup('cpu')
        model=make_response(torch,upstream,8,4,6,3,'cross')
        x,a,c=[torch.randn(5,n) for n in [8,4,6]]
        self.assertTrue(torch.equal(model(x,a,c,torch.zeros(5,1)),torch.zeros(5,3)))
        loss=model(x,a,c,torch.ones(5,1)).square().mean();loss.backward()
        self.assertTrue(all(torch.isfinite(p.grad).all() for p in model.parameters() if p.grad is not None))

if __name__=='__main__':unittest.main()
