"""Fresh read-only reconstruction of all saved diagnostic predictions and inputs."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
import json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'reports/control-diagnostics-2026-11-22';D=ROOT/'data/perturbation-expansion-2026-11-22';O=ROOT/'reports/perturbation-expansion-2026-11-22'

def verify(path):
    summary=json.loads((path/'summary.json').read_text(encoding='utf-8'));cohort=summary['cohort'];protocol=summary['protocol'];seed=summary['seed'];s=pd.read_csv(path/'splits.csv');train=np.flatnonzero(s.split.eq('train'));test=np.flatnonzero(s.split.eq('test'));validation=np.flatnonzero(s.split.eq('validation'))
    assert s.sample_id.is_unique and s.groupby('drug_group').split.nunique().max()==1
    if protocol.startswith('pool_'):assert s.groupby('control_pool').split.nunique().max()==1
    base=O/cohort/f'seed_{seed}' if protocol=='original' else path
    x=np.load(base/'design.npy',mmap_mode='r');y=np.load(base/'delta.npy',mmap_mode='r');prep=np.load(base/'preprocessing.npz');rows=s.source_row.to_numpy()
    source=pd.read_csv(D/cohort/'samples.csv');assert np.array_equal(s.sample_id,source.sample_id.iloc[rows])
    if 'controls_' in protocol:
        ref=json.loads((path/'input_reference.json').read_text(encoding='utf-8'));h=np.load(Path(ref['source_halves'])/'control_halves.npz');features=h['source_feature_indices'];input_half=h[ref['input_half']];target_half=h[ref['target_control_half']]
        raw=input_half[:,np.searchsorted(features,prep['state_features'])];mu=raw[train].mean(0);sd=raw[train].std(0);sd=np.where(sd>1e-6,sd,1)
        np.testing.assert_allclose(mu,prep['xmean']);np.testing.assert_allclose(sd,prep['xstd']);np.testing.assert_array_equal(((raw-mu)/sd).astype(np.float32),x)
        treated=np.load(D/cohort/'ridge_cache/treated.npy',mmap_mode='r');expected=(np.asarray(treated[np.ix_(rows,prep['target_indices'])],float)-target_half[:,np.searchsorted(features,prep['target_indices'])]).astype(np.float32)
        np.testing.assert_array_equal(expected,y)
        parts=json.loads((Path(ref['source_halves'])/'control_partition.json').read_text(encoding='utf-8'));assert all(not set(a['A_source_rows'])&set(a['B_source_rows']) for a in parts)
    if protocol=='pool_holdout':
        # Input transformation independently reconstructed from source, using new train.
        c=np.load(D/cohort/'ridge_cache/control.npy',mmap_mode='r');t=np.load(D/cohort/'ridge_cache/treated.npy',mmap_mode='r');st=np.asarray(c[np.ix_(rows,prep['state_features'])],float)
        med=np.nanmedian(st[train],axis=0);np.testing.assert_allclose(med,prep['state_median']);st=np.where(np.isfinite(st),st,med)
        f=np.load(D/cohort/'drug_features.npz');mp={v:i for i,v in enumerate(f['drug_names'])};fp=f['features'][[mp[v] for v in s.drug]].astype(float);dose=np.log10(s.dose.to_numpy())[:,None]
        raw=np.column_stack([st,fp,dose,fp*dose]);mu=raw[train].mean(0);sd=raw[train].std(0);cols=np.flatnonzero(sd>1e-6)
        np.testing.assert_array_equal(cols,prep['input_columns']);np.testing.assert_array_equal(((raw[:,cols]-mu[cols])/sd[cols]).astype(np.float32),x)
        np.testing.assert_array_equal((t[np.ix_(rows,prep['target_indices'])]-c[np.ix_(rows,prep['target_indices'])]).astype(np.float32),y)
        assert np.isfinite(y[train]).all()
    checks={};grid=pd.read_csv(path/'validation_grid.csv');groups=s.drug_group.to_numpy()
    for name in summary['verification']:
        m=np.load(path/f'{name}_model.npz');b=m['coefficient'];inter=m['intercept'];expected=np.asarray(x[test],float)@b+inter;stored=np.load(path/f'test_{name}_prediction.npy')
        np.testing.assert_allclose(expected,stored,atol=1e-6,rtol=1e-6)
        mse=np.mean((np.asarray(y[test],float)-expected)**2,axis=1);mae=np.mean(abs(np.asarray(y[test],float)-expected),axis=1)
        recorded=pd.read_csv(path/f'test_{name}_metrics.csv');np.testing.assert_allclose(mse,recorded.delta_mse,rtol=1e-8,atol=1e-10);np.testing.assert_allclose(mae,recorded.delta_mae,rtol=1e-8,atol=1e-10)
        macro=float(pd.DataFrame({'g':groups[test],'e':mse}).groupby('g').e.mean().mean());np.testing.assert_allclose(macro,summary['models'][name]['mse'],atol=1e-10)
        candidates=grid[grid.model.isin(['block','ordinary'])] if name=='block' else grid[grid.model.eq(name)]
        np.testing.assert_allclose(candidates.validation_mse.min(),summary['models'][name]['validation_mse'],atol=1e-9)
        assert summary['verification'][name]['passed'];checks[name]={'saved_predictions_and_macro_metrics':True,'validation_minimum':True}
    result={'passed':True,'protocol':protocol,'cohort':cohort,'seed':seed,'input_alignment':True,'drug_isolation':True,'pool_isolation':True if protocol.startswith('pool_') else None,'models':checks}
    (path/'independent_verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8');return result

if __name__=='__main__':
    done=[]
    for path in sorted(R.glob('*/*/summary.json')):
        done.append(verify(path.parent));print('Verified',path.parent.name,path.parent.parent.name,flush=True)
    assert len(done)==36,('Expected 36 main/control diagnostic runs',len(done))
    cellchecks=[]
    for path in sorted(R.glob('*/cellwise_20261120/cellwise_summary.json')):
        d=json.loads(path.read_text(encoding='utf-8'));base=O/d['cohort']/'seed_20261120';s=pd.read_csv(base/'splits.csv');x=np.load(base/'design.npy',mmap_mode='r');y=np.load(base/'delta.npy',mmap_mode='r');sc=np.load(base/'preprocessing.npz')['state_columns'];te=np.flatnonzero(s.split.eq('test'));grid=pd.read_csv(path.parent/'validation_grid.csv')
        for name in ['cellwise_state','cellwise_ordinary']:
            expected=np.zeros((len(te),y.shape[1]));design=x if name=='cellwise_ordinary' else np.asarray(x[:,sc])
            for cell in sorted(s.cell.unique()):
                loc=np.flatnonzero(s.cell.iloc[te].eq(cell));ix=te[loc];m=np.load(path.parent/f'{cell}_{name}_model.npz');expected[loc]=np.asarray(design[ix],float)@m['coefficient']+m['intercept']
                sub=grid[grid.cell.eq(cell)&grid.model.eq(name)];assert float(m['alpha'])==sub.loc[sub.validation_mse.idxmin(),'alpha']
            np.testing.assert_allclose(expected,np.load(path.parent/f'{name}_test_prediction.npy'),rtol=1e-6,atol=1e-6)
            mse=np.mean((np.asarray(y[te],float)-expected)**2,axis=1);macro=float(pd.DataFrame({'g':s.drug_group.iloc[te].to_numpy(),'e':mse}).groupby('g').e.mean().mean());np.testing.assert_allclose(macro,d['models'][name]['mse'],atol=1e-10)
        cellchecks.append({'cohort':d['cohort'],'passed':True,'cellwise_predictions_reconstructed':True,'validation_choices':True})
    assert len(cellchecks)==2
    (R/'independent_verification_index.json').write_text(json.dumps({'runs':done,'cellwise':cellchecks},indent=2),encoding='utf-8');print('VERIFIED RUNS',len(done),'CELLWISE',len(cellchecks))
