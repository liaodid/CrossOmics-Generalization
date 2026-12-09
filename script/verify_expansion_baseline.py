"""Independently reconstruct expansion preprocessing, predictions and errors."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
import json,hashlib,argparse
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/perturbation-expansion-2026-11-22';REPORT=ROOT/'reports/perturbation-expansion-2026-11-22'

def verify(cohort,seed):
    path=DATA/cohort;out=REPORT/cohort/f'seed_{seed}'
    s=pd.read_csv(out/'splits.csv');original=pd.read_csv(path/'samples.csv');prep=np.load(out/'preprocessing.npz')
    rows=prep['source_rows'];train=np.flatnonzero(s.split.eq('train'))
    np.testing.assert_array_equal(s.sample_id,original.sample_id.iloc[rows])
    assert s.sample_id.is_unique and s.groupby('drug_group').split.nunique().max()==1 and s.groupby('drug').split.nunique().max()==1
    f=np.load(path/'drug_features.npz');fp=f['features'];mapping={str(n):i for i,n in enumerate(f['drug_names'])};fi=np.array([mapping[n] for n in s.drug])
    np.testing.assert_array_equal(f['chemical_ids'][fi],s.drug_group)
    unique_hashes=[hashlib.sha256(row.tobytes()).hexdigest() for row in fp]
    hashes=[unique_hashes[j] for j in fi]
    assert pd.DataFrame({'hash':hashes,'split':s.split}).groupby('hash').split.nunique().max()==1
    c=np.load(path/'ridge_cache/control.npy',mmap_mode='r');t=np.load(path/'ridge_cache/treated.npy',mmap_mode='r')
    features=np.load(path/'ridge_cache/feature_ids.npy');targets=prep['target_indices'];states=prep['state_features']
    np.testing.assert_array_equal(features[targets],prep['feature_ids']);assert len(set(features))==len(features)
    x=np.load(out/'design.npy',mmap_mode='r');y=np.load(out/'delta.npy',mmap_mode='r')
    state=np.asarray(c[np.ix_(rows,states)],float)
    np.testing.assert_allclose(np.nanmedian(state[train],axis=0),prep['state_median'],atol=1e-10)
    state=np.where(np.isfinite(state),state,prep['state_median']);dose=np.log10(s.dose.to_numpy(float))[:,None]
    sumx=np.zeros(len(prep['input_columns']));sqx=sumx.copy();train_mask=s.split.eq('train').to_numpy()
    for start in range(0,len(s),512):
        ii=np.arange(start,min(len(s),start+512));chem=fp[fi[ii]].astype(float)
        raw=np.column_stack([state[ii],chem,dose[ii],chem*dose[ii]])[:,prep['input_columns']]
        expected=((raw-prep['xmean'])/prep['xstd']).astype(np.float32)
        np.testing.assert_array_equal(expected,x[ii])
        delta=t[np.ix_(rows[ii],targets)]-c[np.ix_(rows[ii],targets)]
        np.testing.assert_allclose(delta,y[ii],atol=0,rtol=0,equal_nan=True)
        local=raw[train_mask[ii]];sumx+=local.sum(0);sqx+=(local*local).sum(0)
    np.testing.assert_allclose(sumx/len(train),prep['xmean'],atol=1e-9)
    np.testing.assert_allclose(np.sqrt(np.maximum(sqx/len(train)-(sumx/len(train))**2,0)),prep['xstd'],rtol=1e-6,atol=1e-8)
    assert np.isfinite(y[train]).all()
    groups=s.drug_group.to_numpy();cells=s.cell.astype(str).to_numpy();ym=y[train].astype(float)
    mean=np.stack([ym[groups[train]==g].mean(0) for g in sorted(set(groups[train]))]).mean(0)
    np.testing.assert_allclose(mean,prep['global_mean_delta'],atol=1e-10)
    cell_means={}
    for cell in set(cells[train]):
        jj=np.flatnonzero(cells[train]==cell);gg=groups[train][jj]
        cell_means[cell]=np.stack([ym[jj[gg==g]].mean(0) for g in sorted(set(gg))]).mean(0)
    for cell,values in zip(prep['cell_names'],prep['cell_mean_delta']):np.testing.assert_allclose(values,cell_means[cell],atol=1e-10)
    scores=pd.read_csv(out/'alpha_validation.csv');summary=json.loads((out/'metrics_summary.json').read_text())
    models={};equations={}
    for name in ['ridge','state_only_ridge']:
        m=np.load(out/f'{name}_model.npz');b=m['coefficient'];intercept=m['intercept'];alpha=float(m['alpha'])
        design=x if name=='ridge' else np.asarray(x[:,prep['state_columns']])
        if design.shape[1]==0:design=np.zeros((len(s),1),np.float32)
        residual=alpha*b.copy();cross=np.zeros_like(b);residual_sum=np.zeros(len(targets))
        for pos in range(0,len(train),512):
            jj=train[pos:pos+512];xx=design[jj].astype(float);yy=y[jj].astype(float);error=xx@b+intercept-yy
            residual+=xx.T@error;cross+=xx.T@yy;residual_sum+=error.sum(0)
        relative=float(np.linalg.norm(residual)/max(1,np.linalg.norm(cross)))
        assert relative<1e-6,(name,relative)
        assert np.max(np.abs(residual_sum))/len(train)<1e-7
        ss=scores[scores.model.eq(name)];assert alpha==ss.loc[ss.validation_macro_drug_delta_mse.idxmin(),'alpha']
        models[name]=(design,b,intercept);equations[name]=relative
    coverage={}
    for split in ['validation','test']:
        ix=np.flatnonzero(s.split.eq(split));p=np.load(out/f'{split}_predictions.npz')
        np.testing.assert_array_equal(p['sample_ids'],s.sample_id.iloc[ix]);np.testing.assert_array_equal(p['drug_groups'],groups[ix])
        cc=c[np.ix_(rows[ix],targets)].astype(float);tt=t[np.ix_(rows[ix],targets)].astype(float)
        np.testing.assert_allclose(p['observed'],tt,equal_nan=True);np.testing.assert_allclose(p['control'],cc,equal_nan=True)
        mask=np.isfinite(cc)&np.isfinite(tt);den=mask.sum(1);assert (den>0).all()
        coverage[split]={'fraction':float(mask.mean()),'min_observed':int(den.min()),'max_observed':int(den.max())}
        predictions={'no_change':cc,'mean_delta':cc+mean,'cell_mean_delta':cc+np.stack([cell_means.get(v,mean) for v in cells[ix]])}
        for name,(design,b,intercept) in models.items():predictions[name]=cc+design[ix]@b+intercept
        for name,pred in predictions.items():
            if name!='no_change':np.testing.assert_allclose(pred,p[name],atol=1e-9,rtol=1e-9,equal_nan=True)
            err=np.where(mask,tt-pred,0);mse=(err*err).sum(1)/den;mae=np.abs(err).sum(1)/den
            saved=pd.read_csv(out/f'{split}_{name}_conditions.csv');np.testing.assert_allclose(mse,saved.delta_mse,atol=1e-10)
            np.testing.assert_allclose(mae,saved.delta_mae,atol=1e-10)
            macro=pd.DataFrame({'g':groups[ix],'v':mse}).groupby('g').v.mean().mean()
            np.testing.assert_allclose(macro,summary[split][name]['macro_drug_delta_mse'],rtol=1e-9,atol=1e-10)
            if split=='validation' and name in models:
                m=np.load(out/f'{name}_model.npz');chosen=scores[scores.model.eq(name)&scores.alpha.eq(float(m['alpha']))]
                np.testing.assert_allclose(macro,chosen.validation_macro_drug_delta_mse.iloc[0],rtol=1e-9,atol=1e-10)
    result={'cohort':cohort,'seed':seed,'passed':True,'ridge_equation_relative_residual':equations,'target_coverage':coverage,
        'checks':['source rows','chemical identity and identical fingerprints in one split','train state median/scaling',
        'source delta reconstruction','train complete targets','saved model predictions','normal equations and intercept',
        'training mean baselines','masked errors and macro-group MSE','validation alpha choice']}
    (out/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');p.add_argument('--seed',type=int,default=20261120)
    a=p.parse_args();verify(a.cohort,a.seed)
