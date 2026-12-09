"""Residual Ridge benchmarks: unseen drug groups, observed-only response labels."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
os.environ.setdefault('OMP_NUM_THREADS','4')
import argparse
import json
import time
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/perturbation-baselines-2026-11-20'
REPORT=ROOT/'reports/perturbation-baselines-2026-11-20'


def json_safe(value):
    if isinstance(value,dict):return {k:json_safe(v) for k,v in value.items()}
    if isinstance(value,list):return [json_safe(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def split_drugs(groups,seed):
    groups=np.asarray(groups)
    unique=np.array(sorted(set(groups)))
    if len(unique)<10:raise ValueError('Need >=10 drugs for this heldout pilot')
    np.random.default_rng(seed).shuffle(unique)
    ntest=max(1,int(np.ceil(.2*len(unique))));nval=max(1,int(np.ceil(.2*len(unique))))
    mapping={g:'train' for g in unique}
    mapping.update({g:'test' for g in unique[:ntest]})
    mapping.update({g:'validation' for g in unique[ntest:ntest+nval]})
    return np.array([mapping[g] for g in groups])


def response_metrics(truth,control,prediction):
    mask=np.isfinite(truth)&np.isfinite(control)
    if not np.isfinite(prediction[mask]).all():raise ValueError('Nonfinite prediction on observed labels')
    n=mask.sum(1);denom=np.where(n>0,n,np.nan)
    actual_delta=np.where(mask,truth-control,0.)
    predicted_delta=np.where(mask,prediction-control,0.)
    error=actual_delta-predicted_delta
    def rowcorr(a,b):
        a=np.where(mask,a,0.);b=np.where(mask,b,0.)
        aa=np.where(mask,a-a.sum(1)[:,None]/denom[:,None],0.)
        bb=np.where(mask,b-b.sum(1)[:,None]/denom[:,None],0.)
        product=np.sqrt((aa*aa).sum(1)*(bb*bb).sum(1))
        with np.errstate(divide='ignore',invalid='ignore'):
            return (aa*bb).sum(1)/product
    return pd.DataFrame(dict(n_observed=n,delta_mse=(error**2).sum(1)/denom,
        delta_mae=np.abs(error).sum(1)/denom,delta_pearson=rowcorr(actual_delta,predicted_delta),
        absolute_pearson=rowcorr(truth,prediction)))


def ridge_solutions(x,y,xt,alphas):
    xm=x.mean(0);ym=y.mean(0);xc=x-xm
    ev,u=np.linalg.eigh(xc@xc.T)
    ev=np.maximum(ev,0.);projected=u.T@(y-ym)
    k=(xt-xm)@xc.T@u
    return [k@(projected/(ev[:,None]+a))+ym for a in alphas],(ev,u,projected)


def read_features(path,samples):
    f=np.load(path/'drug_features.npz',allow_pickle=False)
    names=f['drug_names'].astype(str)
    features=f['features'].astype(float)
    ids=f['chemical_ids'].astype(str) if 'chemical_ids' in f else names
    mapping={s:i for i,s in enumerate(names)}
    keep=samples.drug.isin(mapping).to_numpy()
    drug_rows=np.array([mapping[s] for s in samples.loc[keep,'drug']])
    return keep,features[drug_rows],ids[drug_rows]


def summarize(per_condition):
    value_cols=['delta_mse','delta_mae','delta_pearson','absolute_pearson','n_observed']
    by_drug=per_condition.groupby('drug_group',sort=True)[value_cols].mean()
    return dict(n_drugs=len(by_drug),n_conditions=len(per_condition),
        macro_drug_delta_mse=float(by_drug.delta_mse.mean()),
        macro_drug_delta_mae=float(by_drug.delta_mae.mean()),
        median_drug_delta_pearson=float(by_drug.delta_pearson.median()),
        mean_drug_delta_pearson=float(by_drug.delta_pearson.mean()),
        median_drug_absolute_pearson=float(by_drug.absolute_pearson.median()),
        n_drugs_with_defined_delta_pearson=int(by_drug.delta_pearson.notna().sum())),by_drug


def run(cohort,seed=20261120):
    start=time.perf_counter();path=BASE/cohort
    out=REPORT/cohort/f'seed_{seed}';out.mkdir(parents=True,exist_ok=True)
    all_samples=pd.read_csv(path/'samples.csv')
    keep,chemical,identities=read_features(path,all_samples)
    all_samples.loc[~keep].to_csv(out/'excluded_no_drug_features.csv',index=False)
    samples=all_samples.loc[keep].reset_index(drop=True)
    a=np.load(path/'arrays.npz',allow_pickle=False)
    c=a['control'][keep].astype(np.float32)
    t=a['treated'][keep].astype(np.float32)
    feature_ids=a['feature_ids'].astype(str)
    eligible=np.ones(len(feature_ids),dtype=bool)
    if cohort=='task3':
        annotation=pd.read_csv(path/'features.csv')
        np.testing.assert_array_equal(annotation.feature_id.to_numpy(dtype=str),feature_ids)
        # Annotation-defined exclusion, independent of outcomes or split membership.
        known_bovine=annotation.gene_name.fillna('').str.startswith('ENSBTAP').to_numpy()
        eligible &= ~known_bovine
        annotation.loc[known_bovine].to_csv(out/'excluded_known_bovine_features.csv',index=False)
    assert len(samples)==len(c)==len(t)
    samples['drug_group']=identities
    samples['split']=split_drugs(identities,seed)
    samples.to_csv(out/'splits.csv',index=False)
    ix={k:np.flatnonzero(samples.split.eq(k)) for k in ['train','validation','test']}
    train=ix['train']
    # All outcome feature decisions use training measurements only.
    valid=eligible&np.isfinite(c[train]).all(0)&np.isfinite(t[train]).all(0)
    candidates=np.flatnonzero(valid)
    delta_train=t[train][:,candidates]-c[train][:,candidates]
    var=delta_train.var(0)
    select=(var>1e-8)
    if cohort.startswith('task1'):
        select &= ((t[train][:,candidates]>0).mean(0)>=.1)
    candidates=candidates[select];var=var[select]
    targets=candidates[np.argsort(-var,kind='stable')[:2000]]
    if len(targets)<50:raise ValueError(f'Only {len(targets)} complete training targets; need explicit masked-label model')
    # Input state is a train-selected high-variance control subset, not treated data.
    state_candidates=np.flatnonzero(eligible&(np.isfinite(c[train]).mean(0)>=.99))
    state_var=np.nanvar(c[train][:,state_candidates],axis=0)
    state_candidates=state_candidates[state_var>1e-8]
    state_var=np.nanvar(c[train][:,state_candidates],axis=0)
    state_features=state_candidates[np.argsort(-state_var,kind='stable')[:128]]
    state=c[:,state_features].astype(float)
    state_median=np.nanmedian(state[train],axis=0)
    state=np.where(np.isfinite(state),state,state_median)
    dose=pd.to_numeric(samples.dose,errors='raise').to_numpy(float)
    assert (dose>0).all() and np.isfinite(dose).all()
    dose=np.log10(dose)[:,None]
    # Fixed feature engineering permits a separate linear dose slope per descriptor.
    x=np.column_stack([state,chemical,dose,chemical*dose])
    x_finite=np.isfinite(x[train]).all(0)
    x_var=np.zeros(x.shape[1]);x_var[x_finite]=x[train][:,x_finite].var(0)
    input_columns=np.flatnonzero(x_finite&(x_var>1e-12))
    x=x[:,input_columns]
    xmean=x[train].mean(0);xstd=x[train].std(0)
    x=(x-xmean)/xstd
    assert np.isfinite(x).all()
    delta=(t[:,targets]-c[:,targets]).astype(float)
    y=delta[train]
    assert np.isfinite(y).all()
    alphas=[.1,1.,10.,100.,1000.,10000.,100000.]
    validation_preds,fit=ridge_solutions(x[train],y,x[ix['validation']],alphas)
    candidates_scores=[]
    for alpha,pred_delta in zip(alphas,validation_preds):
        rows=ix['validation']
        metrics=response_metrics(t[rows][:,targets],c[rows][:,targets],c[rows][:,targets]+pred_delta)
        metrics['drug_group']=samples.drug_group.iloc[rows].to_numpy()
        score=summarize(metrics)[0]['macro_drug_delta_mse']
        candidates_scores.append(dict(alpha=alpha,validation_macro_drug_delta_mse=score))
    alpha=min(candidates_scores,key=lambda v:v['validation_macro_drug_delta_mse'])['alpha']
    pd.DataFrame(candidates_scores).to_csv(out/'alpha_validation.csv',index=False)
    eigenvalues,eigenvectors,projected=fit
    weights=eigenvectors@(projected/(eigenvalues[:,None]+alpha))
    coefficient=x[train].T@weights
    intercept=y.mean(0)
    # Equal-drug training mean prevents heavily sampled compounds dominating baseline.
    train_groups=samples.drug_group.iloc[train].to_numpy()
    mean_delta=np.stack([y[train_groups==g].mean(0) for g in sorted(set(train_groups))]).mean(0)
    cell_means={}
    for cell in samples.cell.iloc[train].unique():
        cell_rows=np.flatnonzero(samples.cell.iloc[train].eq(cell).to_numpy())
        cell_groups=train_groups[cell_rows]
        cell_means[cell]=np.stack([y[cell_rows[cell_groups==g]].mean(0) for g in sorted(set(cell_groups))]).mean(0)
    np.savez_compressed(out/'model.npz',coefficient=coefficient,intercept=intercept,
        xmean=xmean,xstd=xstd,input_columns=input_columns,state_features=state_features,
        state_median=state_median,target_indices=targets,feature_ids=feature_ids[targets],alpha=alpha,
        global_mean_delta=mean_delta,cell_names=np.array(list(cell_means),dtype=str),cell_mean_delta=np.stack(list(cell_means.values())))
    np.savez_compressed(out/'design.npz',x=x,chemical=chemical)
    pd.DataFrame({'feature_id':feature_ids[targets],'source_index':targets}).to_csv(out/'targets.csv',index=False)
    summary={}
    for split in ['validation','test']:
        rows=ix[split];cc=c[rows][:,targets].astype(float);tt=t[rows][:,targets].astype(float)
        pred_delta=x[rows]@coefficient+intercept
        predictions={'no_change':cc,'mean_delta':cc+mean_delta,
            'cell_mean_delta':cc+np.stack([cell_means.get(cell,mean_delta) for cell in samples.cell.iloc[rows]]),
            'ridge':cc+pred_delta}
        local_summary={}
        for model,pred in predictions.items():
            metrics=response_metrics(tt,cc,pred)
            metrics=pd.concat([samples.iloc[rows].reset_index(drop=True),metrics],axis=1)
            metrics.to_csv(out/f'{split}_{model}_conditions.csv',index=False)
            s,bydrug=summarize(metrics)
            bydrug.to_csv(out/f'{split}_{model}_drugs.csv')
            local_summary[model]=s
        np.savez_compressed(out/f'{split}_predictions.npz',observed=tt,control=cc,
            ridge=predictions['ridge'],mean_delta=predictions['mean_delta'],
            cell_mean_delta=predictions['cell_mean_delta'],drug_groups=samples.drug_group.iloc[rows].to_numpy(dtype=str),
            sample_ids=samples.sample_id.iloc[rows].to_numpy(dtype=str),feature_ids=feature_ids[targets])
        for model,s in local_summary.items():
            s['relative_mse_reduction_vs_no_change']=1-s['macro_drug_delta_mse']/local_summary['no_change']['macro_drug_delta_mse']
            s['relative_mse_reduction_vs_mean_delta']=1-s['macro_drug_delta_mse']/local_summary['mean_delta']['macro_drug_delta_mse']
        summary[split]=local_summary
    config=dict(cohort=cohort,seed=seed,n_conditions=len(samples),n_drug_groups=len(set(identities)),
        split_counts={k:len(v) for k,v in ix.items()},split_drugs=samples.groupby('split').drug_group.nunique().to_dict(),
        excluded_conditions_no_drug_features=int((~keep).sum()),n_targets=len(targets),n_control_state_features=len(state_features),
        n_chemical_features=chemical.shape[1],n_variable_design_features=x.shape[1],alpha=alpha,
        excluded_known_bovine_features=int((~eligible).sum()),
        species_filter=('exclude known ENSBTAP bovine rows from inputs and targets; not a comprehensive species audit' if cohort=='task3' else 'source RNA features'),
        target_selection='training-complete control and treated labels; top2000 delta variance; RNA positive>=10%',
        features='train-selected control state + drug descriptor + log10dose + descriptor*log10dose; train zscore',
        splits='chemical identity held out across all doses, cells, repetitions; 60/20/20 approximately',
        estimator='ordinary residual Ridge with intercept; validation-selected alpha; no refit',
        baseline_mean='training mean delta equal-weighted by drug; conditional baseline per cell with global fallback',
        evaluation='observed treated/control mask; conditions macro-averaged within drug, then equal drugs',
        elapsed_seconds=round(time.perf_counter()-start,2))
    (out/'config.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    (out/'metrics_summary.json').write_text(json.dumps(json_safe(summary),indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(json_safe({'config':config,'test':summary['test']}),indent=2,allow_nan=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');p.add_argument('--seed',type=int,default=20261120)
    args=p.parse_args();run(args.cohort,args.seed)
