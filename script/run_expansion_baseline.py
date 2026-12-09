"""Source-specific expansion baselines with bounded-memory feature preparation."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
os.environ.setdefault('OMP_NUM_THREADS','4')
import argparse,json,time,gc
import numpy as np
import pandas as pd
from expansion_ridge import ridge_models
from perturbation_linear_baselines import split_drugs,response_metrics,summarize,json_safe

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/perturbation-expansion-2026-11-22'
REPORT=ROOT/'reports/perturbation-expansion-2026-11-22'
ALPHAS=[.1,1.,10.,100.,1000.,10000.,100000.]

def save_json(path,value):path.write_text(json.dumps(json_safe(value),indent=2,allow_nan=False),encoding='utf-8')

def array_cache(path):
    """Uncompress one array at a time and expose memory maps, keyed to source file."""
    source=path/'arrays.npz';stamp={'size':source.stat().st_size,'mtime_ns':source.stat().st_mtime_ns}
    cache=path/'ridge_cache';cache.mkdir(exist_ok=True)
    marker=cache/'source.json'
    valid=marker.exists() and json.loads(marker.read_text())==stamp
    with np.load(source,allow_pickle=False) as a:
        for key in ['control','treated','feature_ids']:
            dest=cache/f'{key}.npy'
            if not valid or not dest.exists():np.save(dest,a[key])
    save_json(marker,stamp)
    return [np.load(cache/f'{key}.npy',mmap_mode='r',allow_pickle=False) for key in ['control','treated','feature_ids']]

def train_feature_stats(c,t,source_rows,train,positive_rule,eligible):
    rows=source_rows[train];p=c.shape[1]
    complete=np.zeros(p,bool);dv=np.zeros(p);coverage=np.zeros(p);cv=np.zeros(p);positive=np.zeros(p)
    for start in range(0,p,256):
        end=min(p,start+256);cc=np.asarray(c[rows,start:end]);tt=np.asarray(t[rows,start:end])
        coverage[start:end]=np.isfinite(cc).mean(0)
        ok=np.isfinite(cc).all(0)&np.isfinite(tt).all(0)
        complete[start:end]=ok
        if ok.any():dv[start:end][ok]=(tt[:,ok]-cc[:,ok]).var(0,dtype=np.float64)
        present=np.isfinite(cc).any(0)
        if present.any():cv[start:end][present]=np.nanvar(cc[:,present],axis=0,dtype=np.float64)
        positive[start:end]=(tt>0).mean(0)
    candidates=np.flatnonzero(eligible&complete&(dv>1e-8)&((positive>=.1) if positive_rule else True))
    targets=candidates[np.argsort(-dv[candidates],kind='stable')[:2000]]
    states=np.flatnonzero(eligible&(coverage>=.99)&(cv>1e-8))
    states=states[np.argsort(-cv[states],kind='stable')[:128]]
    return targets,states,pd.DataFrame(dict(eligible=eligible,train_complete=complete,train_delta_variance=dv,
        train_control_coverage=coverage,train_control_variance=cv,train_treated_positive_fraction=positive))

def mean_baselines(y,s,train):
    groups=s.drug_group.to_numpy();cells=s.cell.astype(str).to_numpy()
    global_mean=np.stack([np.asarray(y[train[groups[train]==g]],dtype=float).mean(0) for g in sorted(set(groups[train]))]).mean(0)
    cell_means={}
    for cell in sorted(set(cells[train])):
        rows=train[cells[train]==cell]
        cell_means[cell]=np.stack([np.asarray(y[rows[groups[rows]==g]],dtype=float).mean(0) for g in sorted(set(groups[rows]))]).mean(0)
    return global_mean,cell_means

def run(cohort,seed):
    started=time.perf_counter();path=DATA/cohort;out=REPORT/cohort/f'seed_{seed}';out.mkdir(parents=True,exist_ok=True)
    original=pd.read_csv(path/'samples.csv');f=np.load(path/'drug_features.npz',allow_pickle=False)
    mapping={str(n):i for i,n in enumerate(f['drug_names'])};keep=original.drug.isin(mapping).to_numpy()
    original.loc[~keep].to_csv(out/'excluded_no_drug_features.csv',index=False)
    source_rows=np.flatnonzero(keep);s=original.loc[keep].reset_index(drop=True)
    assert s.sample_id.is_unique
    fp=f['features'].astype(np.float32);fi=np.array([mapping[n] for n in s.drug])
    assert np.isfinite(fp).all()
    ids=f['chemical_ids'].astype(str);s['drug_group']=ids[fi];s['source_row']=source_rows
    s['split']=split_drugs(s.drug_group,seed);s.to_csv(out/'splits.csv',index=False)
    ix={split:np.flatnonzero(s.split.eq(split)) for split in ['train','validation','test']};train=ix['train'];n=len(s)
    c,t,feature_ids=array_cache(path);p=c.shape[1]
    assert len(original)==len(c)==len(t) and c.shape==t.shape
    assert len(set(feature_ids))==len(feature_ids)
    eligible=np.ones(p,bool)
    ann=pd.read_csv(path/'features.csv')
    if 'model_eligible' in ann:
        eligible &= ann.model_eligible.astype(str).str.lower().isin(['true','1']).to_numpy()
    targets,states,stats=train_feature_stats(c,t,source_rows,train,cohort.startswith('task1') and 'lincs' not in cohort,eligible)
    print(f'Prepared {cohort}: rows={n}, train={len(train)}, targets={len(targets)}, state={len(states)}',flush=True)
    stats.insert(0,'feature_id',feature_ids);stats.to_csv(out/'feature_selection_audit.csv',index=False)
    if len(targets)<50:raise ValueError(f'{len(targets)} complete training targets; need separate missing-label method')
    state=np.asarray(c[np.ix_(source_rows,states)],dtype=float);med=np.nanmedian(state[train],axis=0)
    state=np.where(np.isfinite(state),state,med)
    dose=pd.to_numeric(s.dose,errors='raise').to_numpy(float)
    assert np.isfinite(dose).all() and (dose>0).all();dose=np.log10(dose)[:,None]
    def raw_design(rows):
        chem=fp[fi[rows]].astype(float)
        return np.column_stack([state[rows],chem,dose[rows],chem*dose[rows]])
    width=len(states)+2*fp.shape[1]+1;sums=np.zeros(width);squares=np.zeros(width)
    for start in range(0,len(train),512):
        xx=raw_design(train[start:start+512]);sums+=xx.sum(0);squares+=(xx*xx).sum(0)
    mu=sums/len(train);sd=np.sqrt(np.maximum(squares/len(train)-mu*mu,0))
    cols=np.flatnonzero(sd>1e-6);mu=mu[cols];sd=sd[cols]
    x=np.lib.format.open_memmap(out/'design.npy',mode='w+',dtype=np.float32,shape=(n,len(cols)))
    y=np.lib.format.open_memmap(out/'delta.npy',mode='w+',dtype=np.float32,shape=(n,len(targets)))
    for start in range(0,n,512):
        rows=np.arange(start,min(n,start+512));src=source_rows[rows]
        x[rows]=((raw_design(rows)[:,cols]-mu)/sd).astype(np.float32)
        y[rows]=(t[np.ix_(src,targets)]-c[np.ix_(src,targets)]).astype(np.float32)
    x.flush();y.flush();assert np.isfinite(y[train]).all()
    state_cols=np.flatnonzero(cols<len(states));xs=np.asarray(x[:,state_cols])
    models={};alpha_rows=[]
    for name,design in [('ridge',x),('state_only_ridge',xs)]:
        # No-state cohorts have only an intercept in this ablation.
        if design.shape[1]==0:design=np.zeros((n,1),np.float32)
        best=None
        print(f'Fitting {name}: {len(train)} x {design.shape[1]} training design',flush=True)
        for alpha,b,intercept in ridge_models(design,y,ALPHAS,rows=train):
            rows=ix['validation'];src=source_rows[rows]
            cc=np.asarray(c[np.ix_(src,targets)],float);tt=np.asarray(t[np.ix_(src,targets)],float)
            pred=cc+design[rows]@b+intercept
            metrics=response_metrics(tt,cc,pred);metrics['drug_group']=s.drug_group.iloc[rows].to_numpy()
            score=summarize(metrics)[0]['macro_drug_delta_mse']
            alpha_rows.append(dict(model=name,alpha=alpha,validation_macro_drug_delta_mse=score))
            if best is None or score<best[0]:best=(score,alpha,b.copy(),intercept.copy())
        print(f'Selected {name}: alpha={best[1]}, validation_mse={best[0]:.6g}',flush=True)
        models[name]=best
        np.savez_compressed(out/f'{name}_model.npz',coefficient=best[2],intercept=best[3],alpha=best[1])
    pd.DataFrame(alpha_rows).to_csv(out/'alpha_validation.csv',index=False)
    mean,cell_means=mean_baselines(y,s,train)
    np.savez_compressed(out/'preprocessing.npz',source_rows=source_rows,state_features=states,state_median=med,
        input_columns=cols,xmean=mu,xstd=sd,target_indices=targets,feature_ids=feature_ids[targets],state_columns=state_cols,
        global_mean_delta=mean,cell_names=np.array(list(cell_means)),cell_mean_delta=np.stack(list(cell_means.values())))
    pd.DataFrame({'feature_id':feature_ids[targets],'source_index':targets}).to_csv(out/'targets.csv',index=False)
    summary={}
    for split in ['validation','test']:
        rows=ix[split];src=source_rows[rows];cc=np.asarray(c[np.ix_(src,targets)],float);tt=np.asarray(t[np.ix_(src,targets)],float)
        preds={'no_change':cc,'mean_delta':cc+mean,
            'cell_mean_delta':cc+np.stack([cell_means.get(str(cell),mean) for cell in s.cell.iloc[rows]])}
        for name,design in [('ridge',x),('state_only_ridge',xs)]:
            if design.shape[1]==0:design=np.zeros((n,1),np.float32)
            _,_,b,intercept=models[name];preds[name]=cc+design[rows]@b+intercept
        local={}
        for name,pred in preds.items():
            metrics=pd.concat([s.iloc[rows].reset_index(drop=True),response_metrics(tt,cc,pred)],axis=1)
            metrics.to_csv(out/f'{split}_{name}_conditions.csv',index=False)
            local[name],bydrug=summarize(metrics);bydrug.to_csv(out/f'{split}_{name}_drugs.csv')
        for name,v in local.items():
            for ref in ['no_change','mean_delta','cell_mean_delta','state_only_ridge']:
                v[f'relative_mse_reduction_vs_{ref}']=1-v['macro_drug_delta_mse']/local[ref]['macro_drug_delta_mse']
        # Large prediction matrices are uncompressed: bounded-memory writes and fast audit reads.
        np.savez(out/f'{split}_predictions.npz',observed=tt,control=cc,
            **{k:v for k,v in preds.items() if k!='no_change'},sample_ids=s.sample_id.iloc[rows].to_numpy(dtype=str),
            drug_groups=s.drug_group.iloc[rows].to_numpy(dtype=str),feature_ids=feature_ids[targets])
        summary[split]=local
        del preds,cc,tt;gc.collect()
    config=dict(cohort=cohort,seed=seed,n_conditions=n,n_drug_labels=int(s.drug.nunique()),n_drug_groups=int(s.drug_group.nunique()),
        n_cells=int(s.cell.nunique()),split_counts={k:len(v) for k,v in ix.items()},split_drugs=s.groupby('split').drug_group.nunique().to_dict(),
        n_targets=len(targets),n_state_features=len(states),n_chemical_features=fp.shape[1],n_design_features=len(cols),
        alpha=models['ridge'][1],state_only_alpha=models['state_only_ridge'][1],elapsed_seconds=round(time.perf_counter()-started,2),
        solver='dual if n_train < n_features else chunked primal; ordinary Ridge with intercept; no refit',
        target_rule='training complete control and treated; variable delta; top2000; count-RNA positive >=10%',
        evaluation='observed-only; equal-weight drug groups after averaging conditions; source-specific endpoint/scale',
        state_ablation='state-selected input only, independently validation-tuned; same split/targets/mask',
        preprocessing='training-only median, feature selection and scaling; design stored float32, solver float64')
    save_json(out/'config.json',config);save_json(out/'metrics_summary.json',summary)
    print(json.dumps({'config':config,'test':json_safe(summary['test'])},indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');p.add_argument('--seed',type=int,default=20261120)
    args=p.parse_args();run(args.cohort,args.seed)
