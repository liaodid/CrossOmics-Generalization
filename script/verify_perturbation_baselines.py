"""Independent audit of persisted baseline inputs, predictions and reported errors."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
import json
import hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/perturbation-baselines-2026-11-20'
REPORT=ROOT/'reports/perturbation-baselines-2026-11-20'

def clean(v):
    if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
    if isinstance(v,list):return [clean(x) for x in v]
    if isinstance(v,float) and not np.isfinite(v):return None
    return v

def verify(cohort,seed):
    source=DATA/cohort;out=REPORT/cohort/f'seed_{seed}'
    s=pd.read_csv(out/'splits.csv');original=pd.read_csv(source/'samples.csv')
    assert original.sample_id.is_unique and s.sample_id.is_unique
    source_rows=original.set_index('sample_id').index.get_indexer(s.sample_id)
    assert (source_rows>=0).all()
    for col in ['drug','drug_group']:
        assert s.groupby(col).split.nunique().max()==1
    f=np.load(source/'drug_features.npz',allow_pickle=False)
    mapping={n:i for i,n in enumerate(f['drug_names'])}
    fi=np.array([mapping[n] for n in s.drug])
    chemical=f['features'][fi].astype(float)
    np.testing.assert_array_equal(f['chemical_ids'][fi],s.drug_group.to_numpy())
    hashes=[hashlib.sha256(row.tobytes()).hexdigest() for row in chemical]
    assert pd.DataFrame({'hash':hashes,'split':s.split}).groupby('hash').split.nunique().max()==1
    m=np.load(out/'model.npz',allow_pickle=False)
    a=np.load(source/'arrays.npz',allow_pickle=False)
    # Release large whole-RNA arrays before loading the next one.
    full=a['control'];c=full[source_rows][:,m['target_indices']].astype(float)
    state=full[source_rows][:,m['state_features']].astype(float);del full
    full=a['treated'];t=full[source_rows][:,m['target_indices']].astype(float);del full
    np.testing.assert_array_equal(a['feature_ids'][m['target_indices']],m['feature_ids'])
    assert len(set(a['feature_ids']))==len(a['feature_ids'])
    if cohort=='task3':
        annotation=pd.read_csv(source/'features.csv')
        bovine=annotation.gene_name.fillna('').str.startswith('ENSBTAP').to_numpy()
        assert not bovine[m['target_indices']].any()
        assert not bovine[m['state_features']].any()
        assert len(pd.read_csv(out/'excluded_known_bovine_features.csv'))==int(bovine.sum())
    tr=np.flatnonzero(s.split.eq('train'));groups=s.drug_group.to_numpy()
    assert np.isfinite(c[tr]).all() and np.isfinite(t[tr]).all()
    np.testing.assert_allclose(np.nanmedian(state[tr],axis=0),m['state_median'])
    state=np.where(np.isfinite(state),state,m['state_median'])
    dose=np.log10(s.dose.to_numpy(float))[:,None]
    raw=np.column_stack([state,chemical,dose,chemical*dose])[:,m['input_columns']]
    np.testing.assert_allclose(raw[tr].mean(0),m['xmean'],atol=1e-12)
    np.testing.assert_allclose(raw[tr].std(0),m['xstd'],atol=1e-12)
    x=(raw-m['xmean'])/m['xstd']
    np.testing.assert_allclose(x,np.load(out/'design.npz')['x'],atol=1e-12)
    # Runner fits float32 differences promoted to float64; reproduce that scale.
    y=(t[tr].astype(np.float32)-c[tr].astype(np.float32)).astype(float)
    global_mean=np.stack([y[groups[tr]==g].mean(0) for g in sorted(set(groups[tr]))]).mean(0)
    np.testing.assert_allclose(global_mean,m['global_mean_delta'],atol=1e-12)
    cell_mean={}
    for cell in s.cell.iloc[tr].unique():
        rows=np.flatnonzero(s.cell.iloc[tr].eq(cell));gg=groups[tr][rows]
        cell_mean[cell]=np.stack([y[rows[gg==g]].mean(0) for g in sorted(set(gg))]).mean(0)
    # Independent normal equation residual verifies the fitted Ridge objective.
    b=m['coefficient'];alpha=float(m['alpha']);intercept=m['intercept']
    residual=x[tr].T@(x[tr]@b+intercept-y)+alpha*b
    relative_residual=float(np.linalg.norm(residual)/max(1.,np.linalg.norm(x[tr].T@y)))
    assert relative_residual<1e-7,relative_residual
    scores=pd.read_csv(out/'alpha_validation.csv')
    assert float(scores.loc[scores.validation_macro_drug_delta_mse.idxmin(),'alpha'])==alpha
    summary=json.loads((out/'metrics_summary.json').read_text(encoding='utf-8'))
    coverage={}
    for split in ['validation','test']:
        rows=np.flatnonzero(s.split.eq(split));p=np.load(out/f'{split}_predictions.npz')
        np.testing.assert_array_equal(p['sample_ids'],s.sample_id.iloc[rows].to_numpy())
        np.testing.assert_allclose(p['control'],c[rows],equal_nan=True)
        np.testing.assert_allclose(p['observed'],t[rows],equal_nan=True)
        expected={'no_change':c[rows],'ridge':c[rows]+x[rows]@b+intercept,
                  'mean_delta':c[rows]+global_mean,
                  'cell_mean_delta':c[rows]+np.stack([cell_mean.get(cell,global_mean) for cell in s.cell.iloc[rows]])}
        mask=np.isfinite(t[rows])&np.isfinite(c[rows]);n=mask.sum(1)
        assert (n>0).all()
        coverage[split]=dict(min_observed=int(n.min()),max_observed=int(n.max()),fraction=float(mask.mean()))
        for name,pred in expected.items():
            if name!='no_change':np.testing.assert_allclose(p[name],pred,rtol=1e-10,atol=1e-10,equal_nan=True)
            assert np.isfinite(pred[mask]).all()
            err=np.where(mask,t[rows]-pred,0.)
            row_mse=(err**2).sum(1)/n;row_mae=np.abs(err).sum(1)/n
            persisted=pd.read_csv(out/f'{split}_{name}_conditions.csv')
            np.testing.assert_allclose(row_mse,persisted.delta_mse,atol=1e-12)
            np.testing.assert_allclose(row_mae,persisted.delta_mae,atol=1e-12)
            macro=float(pd.DataFrame({'g':groups[rows],'mse':row_mse}).groupby('g').mse.mean().mean())
            np.testing.assert_allclose(macro,summary[split][name]['macro_drug_delta_mse'],atol=1e-12)
            if split=='validation' and name=='ridge':
                np.testing.assert_allclose(macro,scores.loc[scores.alpha.eq(alpha),'validation_macro_drug_delta_mse'].iloc[0],rtol=1e-6)
    # Strict JSON: undefined correlations are null, not nonstandard NaN literals.
    (out/'metrics_summary.json').write_text(json.dumps(clean(summary),indent=2,allow_nan=False),encoding='utf-8')
    result=dict(cohort=cohort,seed=seed,passed=True,
                checks=['source alignment','unique feature IDs','drug and identical fingerprint split isolation',
                        'train-only state imputation and scaling','training-complete targets','saved model reconstruction',
                        'Ridge normal equations','training mean and cell mean baselines','observed masks',
                        'independent per-condition MSE/MAE and macro-drug MSE','validation-selected alpha'],
                ridge_relative_normal_equation_residual=relative_residual,target_coverage=coverage)
    (out/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result),flush=True)
    return result

if __name__=='__main__':
    import sys
    cohorts=sys.argv[1:] or ['task1_sciplex3','task1','task3']
    results=[verify(c,s) for c in cohorts for s in [20261120,20261121,20261122]]
    (REPORT/'verification.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
