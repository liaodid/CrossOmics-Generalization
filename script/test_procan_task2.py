import unittest
import numpy as np
import pandas as pd
from procan_task2 import paired_ids, masked_metrics, ridge_predict, resolve_name, annotate_metrics


class ProCanTests(unittest.TestCase):
    def test_scored_observation_count_is_not_cohort_metadata_count(self):
        out=annotate_metrics(pd.DataFrame({'uniprot_id':['A'],'n_observed':[900]}),
            pd.DataFrame({'n_observed':[170],'mse':[1.]}))
        self.assertTrue(out.columns.is_unique)
        self.assertEqual(out.n_observed.tolist(),[170])
        self.assertEqual(out.n_observed_in_paired_cohort.tolist(),[900])

    def test_matched_normal_alias_cannot_override_exact_model(self):
        self.assertEqual(resolve_name('HCC1143',{'tumour':'HCC1143','normal':'HCC1143-BL'},
            {'HCC1143':{'tumour','normal'}}),['tumour'])

    def test_stable_id_pairing_and_duplicate_rejection(self):
        self.assertEqual(paired_ids(['b','a','c'], ['a','b','d']), ['a','b'])
        with self.assertRaises(ValueError):paired_ids(['a','a'],['a'])

    def test_missing_labels_never_enter_scores(self):
        y=np.array([[1.,np.nan],[2.,2.],[3.,4.]])
        pred=np.array([[1.,99999.],[2.,2.],[3.,4.]])
        m=masked_metrics(y,pred,np.zeros(2))
        self.assertEqual(m['n_observed'].tolist(),[3,2])
        np.testing.assert_allclose(m['mse'],0)
        np.testing.assert_allclose(m['r2'],1)

    def test_dual_ridge_matches_direct_solution(self):
        x=np.array([[1.,2.],[2.,0.],[3.,4.],[4.,1.]])
        y=np.array([[2.,1.],[4.,2.],[6.,4.],[7.,8.]])
        xt=np.array([[3.,2.],[1.,0.]])
        a=3.;xc=x-x.mean(0);yc=y-y.mean(0)
        expected=(xt-x.mean(0))@np.linalg.solve(xc.T@xc+a*np.eye(2),xc.T@yc)+y.mean(0)
        np.testing.assert_allclose(ridge_predict(x,y,xt,a),expected,rtol=1e-9,atol=1e-9)


if __name__=='__main__':unittest.main()
