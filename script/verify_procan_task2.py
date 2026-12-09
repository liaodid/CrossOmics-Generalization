"""Independently verify saved identities, split boundaries, predictions and metrics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/procan-task2'
OUT=ROOT/'reports/procan-task2-2026-11-20'
RUN=OUT/'ridge_cpu_pilot'
integrity=json.loads((DATA/'verification/file_integrity.json').read_text())
for entry in integrity:
    if entry['file']=='author_processed_protein.zip':
        assert not (DATA/'raw'/entry['file']).exists()
        continue
    assert (DATA/'raw'/entry['file']).stat().st_size==entry['bytes']
    if entry['file'].endswith('.zip'):
        assert entry['zip_valid'] and entry['crc_bad_member'] is None
ss=pd.read_csv(RUN/'splits.csv',index_col='model_id')
assert ss.index.is_unique
assert ss.groupby('group_id')['split'].nunique().max()==1
assert ss.groupby('patient_id')['split'].nunique().max()==1
assert ss.loc[ss.ptds_related_holdout & ss.eligible,'split'].eq('ptds_holdout').all()
assert not ss.loc[ss.split.isin(['train','validation','test']),'ptds_related_holdout'].any()
x=np.load(DATA/'processed/rna_log2tpm.npy',mmap_mode='r')
y=np.load(DATA/'processed/protein_intensity.npy',mmap_mode='r')
assert x.shape[0]==y.shape[0]==len(ss)==923
assert ss.eligible.sum()==920
assert pd.read_csv(OUT/'ptds_overlap.csv').model_id.nunique()==17
assert len(pd.read_csv(OUT/'protein_models_without_merged_rna.csv'))==25
m=np.load(RUN/'ridge_model.npz')
train=np.flatnonzero(ss.split.eq('train'))
f=m['rna_feature_indices'];t=m['protein_target_indices']
assert len(f)==5000 and len(t)==1002
train_y=y[np.ix_(train,t)]
assert np.isfinite(train_y).all()
np.testing.assert_allclose(train_y.mean(0,dtype=float),m['protein_mean'])
train_x=x[np.ix_(train,f)].astype(float)
np.testing.assert_allclose(np.nanmedian(train_x,axis=0),m['rna_median'])
train_x=np.where(np.isfinite(train_x),train_x,m['rna_median'])
np.testing.assert_allclose(train_x.mean(0),m['rna_mean'])
np.testing.assert_allclose(train_x.std(0),m['rna_std'])
scores=pd.read_csv(RUN/'alpha_validation.csv')
assert float(m['alpha'])==scores.loc[scores.iloc[:,1].idxmin(),'alpha']
checks=[]
for name in ['validation','test','ptds_holdout']:
    a=np.load(RUN/f'{name}_predictions.npz')
    rows=np.flatnonzero(ss.split.eq(name))
    assert list(a['model_ids'])==list(ss.index[rows])
    obs=y[np.ix_(rows,t)].astype(float)
    np.testing.assert_allclose(obs,a['observed'],equal_nan=True)
    xx=x[np.ix_(rows,f)].astype(float)
    xx=(np.where(np.isfinite(xx),xx,m['rna_median'])-m['rna_mean'])/m['rna_std']
    pred=xx@m['coefficient']+m['protein_mean']
    np.testing.assert_allclose(pred,a['predicted'],rtol=1e-9,atol=1e-9)
    metrics=pd.read_csv(RUN/f'{name}_per_protein.csv')
    assert metrics.columns.is_unique
    np.testing.assert_array_equal(np.isfinite(obs).sum(0),metrics.n_observed)
    mse=np.nanmean((obs-pred)**2,axis=0)
    baseline_mse=np.nanmean((obs-m['protein_mean'])**2,axis=0)
    r2=1-mse/np.nanvar(obs,axis=0)
    np.testing.assert_allclose(mse,metrics.mse)
    np.testing.assert_allclose(baseline_mse,metrics.baseline_mse)
    np.testing.assert_allclose(r2,metrics.r2,rtol=1e-9,atol=1e-9)
    pearson=np.array([np.corrcoef(obs[np.isfinite(obs[:,j]),j],pred[np.isfinite(obs[:,j]),j])[0,1] for j in range(obs.shape[1])])
    np.testing.assert_allclose(pearson,metrics.pearson,rtol=1e-9,atol=1e-9)
    checks.append(dict(split=name,n_models=len(rows),metrics_recomputed=True,model_predictions_recomputed=True))
result=dict(passed=True,official_files_valid=4,partial_file_deleted=True,
    paired_models=923,eligible_models=920,ptds_unique_overlap=17,
    group_and_patient_leakage=False,training_label_imputation=False,
    metrics_checks=checks,scope='processed measurements; no FASTQ or raw MS reprocessing')
(OUT/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
