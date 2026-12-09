"""Reproducible control/batch diagnostics; old experiments are read-only."""
from pathlib import Path
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4');os.environ.setdefault('OMP_NUM_THREADS','4')
import json,argparse,time,gc
import numpy as np
import pandas as pd
from block_ridge import block_grid
from expansion_ridge import ridge_models
from run_expansion_baseline import train_feature_stats,mean_baselines,ALPHAS
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/perturbation-expansion-2026-11-22';OLD=ROOT/'reports/perturbation-expansion-2026-11-22'
OUT=ROOT/'reports/control-diagnostics-2026-11-22'
DRUG_ALPHAS=[1.,100.,10000.,1000000.,100000000.]

def js(path,value):path.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def stats(y,p,g):
    error=y-p;mse=np.nanmean(error**2,axis=1);mae=np.nanmean(abs(error),axis=1)
    a=y-y.mean(1,keepdims=True);b=p-p.mean(1,keepdims=True)
    den=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)
    rho=np.divide((a*b).sum(1),den,out=np.full(len(a),np.nan),where=den>1e-15)
    df=pd.DataFrame(dict(drug_group=np.asarray(g),delta_mse=mse,delta_mae=mae,delta_pearson=rho))
    by=df.groupby('drug_group').mean();return dict(mse=float(by.delta_mse.mean()),mae=float(by.delta_mae.mean()),delta_pearson_median=float(by.delta_pearson.median()) if by.delta_pearson.notna().any() else None),df

def fresh_design(cohort,s,c,t,out):
    tr=np.flatnonzero(s.split.eq('train'));n=len(s);rows=s.source_row.to_numpy()
    target,state,audit=train_feature_stats(c,t,rows,tr,'lincs' not in cohort,np.ones(c.shape[1],bool))
    audit.to_csv(out/'feature_selection_audit.csv',index=False)
    cf=np.asarray(c[np.ix_(rows,state)],float);med=np.nanmedian(cf[tr],axis=0);cf=np.where(np.isfinite(cf),cf,med)
    f=np.load(DATA/cohort/'drug_features.npz');fp=f['features'];mapping={v:i for i,v in enumerate(f['drug_names'])};chem=fp[[mapping[v] for v in s.drug]].astype(float)
    dose=np.log10(s.dose.to_numpy())[:,None];raw=np.column_stack([cf,chem,dose,chem*dose]);mu=raw[tr].mean(0);sd=raw[tr].std(0);cols=np.flatnonzero(sd>1e-6)
    x=((raw[:,cols]-mu[cols])/sd[cols]).astype(np.float32);y=(t[np.ix_(rows,target)]-c[np.ix_(rows,target)]).astype(np.float32);sc=np.flatnonzero(cols<len(state))
    np.save(out/'design.npy',x);np.save(out/'delta.npy',y)
    np.savez(out/'preprocessing.npz',target_indices=target,state_features=state,state_median=med,input_columns=cols,xmean=mu[cols],xstd=sd[cols],state_columns=sc,source_rows=rows)
    return x,y,sc

def evaluate(cohort,seed,protocol,s,x,y,sc,out,ordinary=True,block=True):
    started=time.perf_counter();tr=np.flatnonzero(s.split.eq('train'));va=np.flatnonzero(s.split.eq('validation'));te=np.flatnonzero(s.split.eq('test'))
    assert len(tr)>10 and len(va)>0 and len(te)>0
    assert s.groupby('drug_group').split.nunique().max()==1
    s.to_csv(out/'splits.csv',index=False);g=s.drug_group.to_numpy();best={};scores=[]
    def candidate(name,sa,da,b,inter,score):
        scores.append(dict(model=name,state_alpha=sa,drug_alpha=da,validation_mse=score))
        if name not in best or score<best[name][0]:best[name]=(score,sa,da,b.copy(),inter.copy())
    for sa,da,b,inter,score in block_grid(x,y,tr,va,g[va],sc,ALPHAS,DRUG_ALPHAS if block else []):
        if da is None:candidate('state',sa,da,b,inter,score)
        if block:candidate('block',sa,da,b,inter,score)
    if ordinary:
        if protocol=='original':
            m=np.load(OLD/cohort/f'seed_{seed}'/'ridge_model.npz');bb=m['coefficient'];ii=m['intercept'];aa=float(m['alpha'])
            score=stats(np.asarray(y[va],float),np.asarray(x[va],float)@bb+ii,g[va])[0]['mse'];candidate('ordinary',aa,aa,bb,ii,score)
        else:
            for aa,bb,ii in ridge_models(x,y,ALPHAS,rows=tr):
                score=stats(np.asarray(y[va],float),np.asarray(x[va],float)@bb+ii,g[va])[0]['mse'];candidate('ordinary',aa,aa,bb,ii,score)
        if block and best['ordinary'][0]<best['block'][0]:best['block']=best['ordinary']
    pd.DataFrame(scores).to_csv(out/'validation_grid.csv',index=False)
    global_mean,cm=mean_baselines(y,s,tr)
    pools={}
    for pool in s.control_pool.unique():
        ix=tr[s.control_pool.iloc[tr].eq(pool).to_numpy()]
        if len(ix):pools[pool]=np.stack([np.asarray(y[ix[g[ix]==v]],float).mean(0) for v in sorted(set(g[ix]))]).mean(0)
    result={'cohort':cohort,'seed':seed,'protocol':protocol,'n_targets':y.shape[1],'n_state':len(sc),'n_design':x.shape[1],
        'counts':{k:int(s.split.eq(k).sum()) for k in ['train','validation','test']},'test_train_pool_overlap':float(s.iloc[te].control_pool.isin(set(s.iloc[tr].control_pool)).mean()),'models':{},'verification':{}}
    yy=np.asarray(y[te],float);xx=np.asarray(x[te],float)
    baseline={'no_change':np.zeros_like(yy),'cell_mean':np.stack([cm.get(v,global_mean) for v in s.cell.iloc[te]]),'pool_mean':np.stack([pools.get(p,cm.get(c,global_mean)) for p,c in zip(s.control_pool.iloc[te],s.cell.iloc[te])])}
    for name,pred in baseline.items():
        score,df=stats(yy,pred,g[te]);result['models'][name]=score;df.to_csv(out/f'test_{name}_metrics.csv',index=False)
    for name,(val,sa,da,b,inter) in best.items():
        pred=xx@b+inter;score,df=stats(yy,pred,g[te]);result['models'][name]={**score,'validation_mse':val,'state_alpha':sa,'drug_alpha':da}
        df.to_csv(out/f'test_{name}_metrics.csv',index=False);np.save(out/f'test_{name}_prediction.npy',pred.astype(np.float32))
        np.savez(out/f'{name}_model.npz',coefficient=b,intercept=inter,state_alpha=sa,drug_alpha=np.nan if da is None else da)
        # Independent normal equation and intercept checks, using original design.
        active=sc if da is None else np.arange(x.shape[1]);pen=np.full(len(active),sa if da is None else da);pen[np.isin(active,sc)]=sa
        residual=pen[:,None]*b[active];rhs=np.zeros_like(residual);sume=np.zeros(y.shape[1])
        for start in range(0,len(tr),512):
            ix=tr[start:start+512];xt=np.asarray(x[ix],float);yt=np.asarray(y[ix],float);err=xt@b+inter-yt
            residual+=xt[:,active].T@err;rhs+=xt[:,active].T@yt;sume+=err.sum(0)
        relative=float(np.linalg.norm(residual)/max(1,np.linalg.norm(rhs)));assert relative<1e-5,(name,relative)
        assert abs(sume).max()/len(tr)<1e-6
        actual=stats(np.asarray(y[va],float),np.asarray(x[va],float)@b+inter,g[va])[0]['mse'];np.testing.assert_allclose(actual,val,rtol=1e-7,atol=1e-8)
        saved=np.load(out/f'test_{name}_prediction.npy');np.testing.assert_allclose(saved,pred,rtol=1e-6,atol=1e-6)
        result['verification'][name]={'passed':True,'normal_equation_relative_residual':relative,'validation_reconstructed':actual}
    if protocol=='original':
        old=json.loads((OLD/cohort/f'seed_{seed}'/'metrics_summary.json').read_text(encoding='utf-8'))['test']
        for new,prior in [('state','state_only_ridge'),('ordinary','ridge')]:np.testing.assert_allclose(result['models'][new]['mse'],old[prior]['macro_drug_delta_mse'],rtol=1e-6,atol=1e-7)
    result['elapsed_seconds']=round(time.perf_counter()-started,2);js(out/'summary.json',result)
    print(json.dumps({k:result[k] for k in ['cohort','seed','protocol','counts','models','elapsed_seconds']}),flush=True)
    return result

def run(cohort,seed,protocol):
    out=OUT/cohort/f'{protocol}_{seed}';out.mkdir(parents=True,exist_ok=True)
    old=OLD/cohort/f'seed_{seed}';s=pd.read_csv(old/'splits.csv')
    if protocol=='original':
        x=np.load(old/'design.npy',mmap_mode='r');y=np.load(old/'delta.npy',mmap_mode='r');sc=np.load(old/'preprocessing.npz')['state_columns']
        js(out/'input_reference.json',{'old_run':str(old),'same_features_targets_scaling':True})
    elif protocol=='pool_holdout':
        rng=np.random.default_rng(seed+810);pool_split={}
        for cell,sub in s.groupby('cell'):
            pools=sorted(sub.control_pool.unique());rng.shuffle(pools);nt=int(np.ceil(.2*len(pools)))
            for i,p in enumerate(pools):pool_split[p]='test' if i<nt else 'validation' if i<2*nt else 'train'
        s['pool_split']=s.control_pool.map(pool_split);keep=s.split.eq(s.pool_split)
        s.loc[~keep].to_csv(out/'discarded_discordant_assignments.csv',index=False);s=s.loc[keep].reset_index(drop=True)
        assert s.groupby('control_pool').split.nunique().max()==1
        c=np.load(DATA/cohort/'ridge_cache/control.npy',mmap_mode='r');t=np.load(DATA/cohort/'ridge_cache/treated.npy',mmap_mode='r');x,y,sc=fresh_design(cohort,s,c,t,out)
    else:raise ValueError(protocol)
    evaluate(cohort,seed,protocol,s,x,y,sc,out)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');p.add_argument('--seed',type=int,default=20261120);p.add_argument('--protocol',default='original');a=p.parse_args();run(a.cohort,a.seed,a.protocol)
