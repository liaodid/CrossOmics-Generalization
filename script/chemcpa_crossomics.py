"""Portable chemCPA-derived residual response experiment; not full chemCPA reproduction."""
import os
os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
import argparse, copy, hashlib, importlib.util, json, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
NATURE20='ARHGAP10 CD44 ANO8 CLASP1 CCN1 GSE1 STON2 WDR11 AKR1C3 CALML5 MARCKS TMED5 CAVIN1 MX1 AKR1B1 BAZ1A TAF1C YBX3 LCP1 NCEH1'.split()

def ranks(x):
    # Per sample, over the SAME fixed common feature panel on both platforms.
    x=np.asarray(x,float)
    frame=pd.DataFrame(x)
    r=frame.rank(axis=1,method='average').to_numpy()
    n=np.isfinite(x).sum(1,keepdims=True)
    return np.where(np.isfinite(x),2*(r-1)/np.maximum(n-1,1)-1,0).astype('float32')

class Standardizer:
    def fit(self,x):
        self.mean=np.nanmean(x,axis=0)
        self.std=np.nanstd(x,axis=0)
        self.std=np.where(self.std>1e-6,self.std,1)
        if not np.isfinite(self.mean).all():raise ValueError('All missing training feature')
        return self
    def transform(self,x):
        return np.nan_to_num((np.asarray(x)-self.mean)/self.std,nan=0).astype('float32')

def macro_mse(y,p,g):
    if not np.isfinite(p[np.isfinite(y)]).all():raise ValueError('Nonfinite prediction on observed target')
    if (np.isfinite(y).sum(1)==0).any():raise ValueError('No observed targets in a sample')
    e=np.nanmean((y-p)**2,axis=1)
    return float(pd.DataFrame({'g':g,'e':e}).groupby('g').e.mean().mean())

def split_labels(groups,seed=20261120):
    unique=np.array(sorted(set(groups)))
    if len(unique)<10:raise ValueError('Too few groups')
    np.random.default_rng(seed).shuffle(unique)
    n=int(np.ceil(.2*len(unique)))
    m={g:'train' for g in unique};m.update({g:'test' for g in unique[:n]});m.update({g:'validation' for g in unique[n:2*n]})
    return np.array([m[g] for g in groups])

def write_json(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def top_valid(a,rows,limit,coverage=.99):
    z=a[rows];v=np.nanvar(z,axis=0)
    eligible=np.flatnonzero((np.isfinite(z).mean(0)>=coverage)&(v>1e-8))
    return eligible[np.argsort(-v[eligible],kind='stable')[:limit]]

def prepare(out,protocol='drug_holdout'):
    out.mkdir(parents=True,exist_ok=True)
    base=ROOT/'data/procan-task2/processed'
    pairs=pd.read_csv(base/'paired_samples.csv')
    splits=pd.read_csv(ROOT/'reports/procan-task2-2026-11-20/ridge_cpu_pilot/splits.csv')
    labels=pairs.model_id.map(splits.set_index('model_id').split).to_numpy(str)
    train=np.flatnonzero(labels=='train')
    r=np.load(base/'rna_log2tpm.npy');p=np.load(base/'protein_intensity.npy')
    rg=pd.read_csv(base/'rna_genes.csv');pg=pd.read_csv(base/'proteins.csv')
    for arm,cohort,source,annotation,idcol,extcol,other in [
        ('rna','task1_sciplex3',r,rg,'ensembl_gene_id','ensembl_gene_id_no_version',p),
        ('protein','task3',p,pg,'uniprot_id','uniprot_id',r)]:
        if protocol=='pool_holdout' and arm!='rna':continue
        dest=out/arm;dest.mkdir(exist_ok=True)
        path=ROOT/'data/perturbation-baselines-2026-11-20'/cohort
        meta=pd.read_csv(path/'samples.csv');ann=pd.read_csv(path/'features.csv')
        data=np.load(path/'arrays.npz');drug=np.load(path/'drug_features.npz')
        assert np.array_equal(data['feature_ids'].astype(str),ann.feature_id.astype(str))
        # Reject ambiguous IDs; never take the first protein group silently.
        good=annotation.loc[~annotation[idcol].duplicated(False)].reset_index()
        ext=ann.loc[~ann[extcol].duplicated(False)].reset_index()
        common=good.merge(ext,left_on=idcol,right_on=extcol,suffixes=('_basal','_perturb'))
        si=common['index_basal'].to_numpy(int);ei=common['index_perturb'].to_numpy(int)
        chosen=top_valid(source[:,si],train,1024 if arm=='rna' else 512,.95)
        si=si[chosen];ei=ei[chosen]
        if len(si)<100:raise ValueError('Insufficient common input panel')
        oi=top_valid(other,train,256,.99)
        oth=Standardizer().fit(other[train][:,oi])
        aux_y=((other[:,oi]-oth.mean)/oth.std).astype('float32')
        chemical_map={n:i for i,n in enumerate(drug['drug_names'].astype(str))}
        keep=meta.drug.isin(chemical_map).to_numpy();meta=meta.loc[keep].reset_index(drop=True)
        di=np.array([chemical_map[n] for n in meta.drug]);chem=drug['features'][di].astype('float32')
        groups=drug['chemical_ids'][di].astype(str)
        meta['drug_group']=groups;meta['split']=split_labels(groups)
        c=data['control'][keep].astype('float32');t=data['treated'][keep].astype('float32')
        training_mask=meta.split.eq('train').to_numpy().copy()
        if protocol=='pool_holdout':training_mask &= split_labels(meta.control_pool.to_numpy(str),20261126)=='train'
        tr=np.flatnonzero(training_mask)
        eligible=np.isfinite(c[tr]).all(0)&np.isfinite(t[tr]).all(0)
        if arm=='protein':eligible &= ~ann.gene_name.fillna('').str.startswith('ENSBTAP').to_numpy()
        var=np.nanvar(t[tr]-c[tr],axis=0)
        eligible &= var>1e-8
        if arm=='rna':eligible &= (t[tr]>0).mean(0)>=.1
        targets=np.flatnonzero(eligible);targets=targets[np.argsort(-var[targets],kind='stable')[:2000]]
        primary_count=len(targets)
        if arm=='protein':
            obs=np.isfinite(t-c)
            named=ann.gene_name.fillna('').isin(NATURE20).to_numpy()
            extra=np.flatnonzero(named & (obs[tr].mean(0)>=.30) & (var>1e-8))
            targets=np.concatenate([targets,np.setdiff1d(extra,targets)])
            audit=ann.loc[named].copy()
            audit['training_observed_fraction']=obs[tr][:,named].mean(0)
            audit['included']=audit.index.isin(targets)
            audit.to_csv(dest/'nature_panel_coverage.csv',index=False)
        dose=pd.to_numeric(meta.dose).to_numpy('float32')[:,None]
        assert np.isfinite(dose).all() and (dose>0).all()
        np.savez_compressed(dest/'prepared.npz',basal_x=ranks(source[:,si]),basal_y=aux_y,basal_split=labels,
            state=ranks(c[:,ei]),chemical=chem,dose=dose,control=c[:,targets],delta=t[:,targets]-c[:,targets],
            aux_mean=oth.mean,aux_std=oth.std)
        meta.to_csv(dest/'samples.csv',index=False)
        common.iloc[chosen].to_csv(dest/'input_panel.csv',index=False)
        target_ann=ann.iloc[targets].copy();target_ann['primary_panel']=np.arange(len(targets))<primary_count
        target_ann.to_csv(dest/'target_panel.csv',index=False)
        (pg if arm=='rna' else rg).iloc[oi].to_csv(dest/'auxiliary_panel.csv',index=False)
        pairs[['model_id','model_name','group_id']].assign(split=labels).to_csv(dest/'basal_samples.csv',index=False)
        write_json(dest/'preparation.json',{'arm':arm,'n_conditions':len(meta),'input_features':len(si),'aux_features':len(oi),'targets':len(targets),
            'primary_targets':primary_count,'basal_train':int(sum(labels=='train')),'basal_validation':int(sum(labels=='validation')),'basal_test':int(sum(labels=='test')),
            'platform_assumption':'within-sample ranks on common fixed feature panel; does not establish domain equivalence',
            'time':'24h time-matched control, not necessarily pretreatment 0h','split_seed':20261120,'protocol':protocol,
            'control_input_coverage_quantiles':np.quantile(np.isfinite(c[:,ei]).mean(1),[0,.25,.5,.75,1]).tolist(),
            'rank_missing_value':'zero rank (median); no missingness indicator; assess domain shift'})
        print('Prepared',arm,len(meta),len(si),len(targets),flush=True)

def torch_setup(device):
    import torch
    torch.set_num_threads(4)
    if device=='cuda' and not torch.cuda.is_available():raise RuntimeError('CUDA requested but unavailable; refusing silent CPU fallback')
    spec=importlib.util.spec_from_file_location('upstream_chemcpa_model',ROOT/'baseline/chemcpa-upstream/chemCPA/model.py')
    upstream=importlib.util.module_from_spec(spec);spec.loader.exec_module(upstream)
    return torch,upstream

def make_response(torch,upstream,nstate,naux,nchem,nout,mode):
    class Response(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.state=upstream.MLP([nstate,128,64],batch_norm=False)
            self.aux=upstream.MLP([naux,128,64],batch_norm=False)
            self.drug=upstream.MLP([nchem,128,64],batch_norm=False)
            self.dose=upstream.GeneralizedSigmoid(1,'cpu','logsigm')
            self.gate=torch.nn.Linear(128,64)
            self.decode=upstream.MLP([64,128,nout],batch_norm=False)
        def forward(self,x,a,c,d):
            h=self.state(x)
            if mode not in ('single','state_only'):
                z=self.aux(a);h=h+torch.sigmoid(self.gate(torch.cat([h,z],1)))*z
            if mode=='state_only':return self.decode(h)
            perturb=self.drug(c)*self.dose(d)
            return self.decode(h+perturb)-self.decode(h)
    return Response()

def fit(torch,model,inputs,y,train,val,groups,epochs,device,seed,score_scale=None,primary_count=None):
    torch.manual_seed(seed);model=model.to(device)
    tensors=[torch.tensor(x,dtype=torch.float32,device=device) for x in inputs]
    target=torch.tensor(np.nan_to_num(y),dtype=torch.float32,device=device)
    mask=torch.tensor(np.isfinite(y),dtype=torch.float32,device=device)
    counts=pd.Series(groups[train]).value_counts()
    weights=np.array([1/counts[g] for g in groups[train]],dtype='float32');weights/=weights.mean()
    weights=torch.tensor(weights,device=device)
    optimizer=torch.optim.AdamW(model.parameters(),lr=1e-3,weight_decay=1e-4)
    best=float('inf');state=None;history=[];stale=0
    rng=np.random.default_rng(seed)
    for epoch in range(epochs):
        model.train()
        order=rng.permutation(len(train))
        for start in range(0,len(order),64):
            pos=order[start:start+64];idx=train[pos]
            pred=model(*[x[idx] for x in tensors]);m=mask[idx]
            loss=(((pred-target[idx])**2*m).sum(1)/m.sum(1).clamp_min(1)*weights[pos]).mean()
            optimizer.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),5);optimizer.step()
        model.eval()
        with torch.no_grad():vp=model(*[x[val] for x in tensors]).cpu().numpy()
        scale=1 if score_scale is None else score_scale
        score=macro_mse((y[val]*scale)[:,:primary_count],(vp*scale)[:,:primary_count],groups[val]);history.append({'epoch':epoch+1,'validation_mse':score})
        if score<best-1e-7:best=score;state=copy.deepcopy(model.state_dict());stale=0
        else:stale+=1
        if stale>=20:break
    model.load_state_dict(state);model.eval()
    with torch.no_grad():pred=np.concatenate([model(*[x[i:i+256] for x in tensors]).cpu().numpy() for i in range(0,len(y),256)])
    return model,pred,history

def score_table(y,p,groups):
    macro_mse(y,p,groups) # Enforce observed-label and prediction validity before aggregation.
    mask=np.isfinite(y);err=np.where(mask,y-p,np.nan)
    cor=[]
    for a,b,m in zip(y,p,mask):
        cor.append(float(np.corrcoef(a[m],b[m])[0,1]) if m.sum()>2 and np.std(a[m])>1e-10 and np.std(b[m])>1e-10 else np.nan)
    nonzero=mask&(np.abs(y)>1e-8)
    return pd.DataFrame({'drug_group':groups,'delta_mse':np.nanmean(err**2,1),'delta_mae':np.nanmean(abs(err),1),
        'delta_pearson':cor,'direction_accuracy':np.sum((np.sign(y)==np.sign(p))&nonzero,1)/np.maximum(nonzero.sum(1),1)})

def run(data,out,arm,epochs,seeds,device,protocol):
    torch,upstream=torch_setup(device)
    path=(data/'pool_holdout'/arm) if protocol=='pool_holdout' else data/arm
    a=np.load(path/'prepared.npz');meta=pd.read_csv(path/'samples.csv')
    target_panel=pd.read_csv(path/'target_panel.csv');primary_count=int(target_panel.primary_panel.sum())
    out=out/arm/protocol;out.mkdir(parents=True,exist_ok=False)
    bsplit=a['basal_split'];bt=np.flatnonzero(bsplit=='train');bv=np.flatnonzero(bsplit=='validation')
    labels=meta.split.to_numpy(str)
    if protocol=='pool_holdout':
        pools=split_labels(meta.control_pool.to_numpy(str),20261126)
        labels=np.where(labels==pools,labels,'discard')
    tr=np.flatnonzero(labels=='train');va=np.flatnonzero(labels=='validation');te=np.flatnonzero(labels=='test')
    if min(len(tr),len(va),len(te))<10:raise ValueError('Insufficient retained rows')
    meta.assign(evaluation_split=labels).to_csv(out/'splits.csv',index=False)
    state=Standardizer().fit(a['state'][tr]);chem=Standardizer().fit(a['chemical'][tr]);ys=Standardizer().fit(a['delta'][tr])
    sx=state.transform(a['state']);cx=chem.transform(a['chemical']);dy=(a['delta']/ys.std).astype('float32')
    # No response centering: zero drug must give zero predicted change.
    np.savez(out/'preprocessing.npz',state_mean=state.mean,state_std=state.std,chemical_mean=chem.mean,chemical_std=chem.std,response_std=ys.std)
    groups=meta.drug_group.to_numpy(str);summaries=[]
    for seed in seeds:
        folder=out/f'seed_{seed}';folder.mkdir()
        torch.manual_seed(seed)
        bx=a['basal_x'];by=a['basal_y'];bg=np.arange(len(by)).astype(str)
        aux={};translator_metrics={}
        for name in ['cross','shuffled']:
            y=by.copy()
            if name=='shuffled':
                rng=np.random.default_rng(seed)
                for rows in [bt,bv]:y[rows]=y[rng.permutation(rows)]
            torch.manual_seed(seed)
            model=upstream.MLP([bx.shape[1],128,by.shape[1]],batch_norm=False)
            model,pred,hist=fit(torch,model,[bx],y,bt,bv,bg,epochs,device,seed)
            with torch.no_grad():aux[name]=model(torch.tensor(a['state'],device=device)).cpu().numpy()
            test=np.flatnonzero(bsplit=='test')
            translator_metrics[name]={'true_test_standardized_mse':macro_mse(by[test],pred[test],bg[test]),'train_mean_baseline_mse':macro_mse(by[test],np.zeros_like(pred[test]),bg[test]),'n_test':len(test)}
            pd.DataFrame({'feature_index':np.arange(by.shape[1]),'n_observed':np.isfinite(by[test]).sum(0),'mse':np.nanmean((by[test]-pred[test])**2,0)}).to_csv(folder/f'translator_{name}_per_feature.csv',index=False)
            np.savez_compressed(folder/f'translator_{name}_predictions.npz',basal_test_indices=test,truth=by[test],prediction=pred[test],auxiliary=aux[name])
            torch.save(model.state_dict(),folder/f'translator_{name}.pt');write_json(folder/f'translator_{name}_history.json',hist)
        write_json(folder/'translator_metrics.json',translator_metrics)
        # Capacity control sees only the original input through a fixed projection.
        proj=np.random.default_rng(seed).normal(size=(sx.shape[1],by.shape[1])).astype('float32')/np.sqrt(sx.shape[1])
        aux['capacity']=sx@proj;aux['single']=np.zeros_like(aux['cross']);aux['state_only']=aux['single']
        np.save(folder/'capacity_projection.npy',proj)
        preds={};model_metrics={}
        for mode in ['state_only','single','capacity','cross','shuffled']:
            az=Standardizer().fit(aux[mode][tr]);ax=az.transform(aux[mode])
            torch.manual_seed(seed)
            model=make_response(torch,upstream,sx.shape[1],ax.shape[1],cx.shape[1],dy.shape[1],mode)
            model,pred,hist=fit(torch,model,[sx,ax,cx,a['dose']],dy,tr,va,groups,epochs,device,seed,ys.std,primary_count)
            pred=pred*ys.std;preds[mode]=pred[te]
            table=score_table(a['delta'][te,:primary_count],pred[te,:primary_count],groups[te]);table.insert(0,'sample_id',meta.sample_id.iloc[te].to_numpy())
            target_result=target_panel.copy()
            for split,rows in [('train',tr),('validation',va),('test',te)]:target_result[f'n_{split}_observed']=np.isfinite(a['delta'][rows]).sum(0)
            target_result['test_mse']=np.nanmean((a['delta'][te]-pred[te])**2,axis=0)
            target_result.to_csv(folder/f'{mode}_per_target.csv',index=False)
            table.to_csv(folder/f'{mode}_test_conditions.csv',index=False)
            bydrug=table.groupby('drug_group').mean(numeric_only=True);bydrug.to_csv(folder/f'{mode}_test_drugs.csv')
            unused=('aux.','gate.','drug.','dose.') if mode=='state_only' else (('aux.','gate.') if mode=='single' else ())
            model_metrics[mode]={'macro_drug_delta_mse':float(bydrug.delta_mse.mean()),'parameters':sum(p.numel() for p in model.parameters()),'active_parameters':sum(p.numel() for n,p in model.named_parameters() if not n.startswith(unused)),'best_epoch':min(hist,key=lambda h:h['validation_mse'])['epoch']}
            torch.save(model.state_dict(),folder/f'{mode}.pt');write_json(folder/f'{mode}_history.json',hist)
            np.savez(folder/f'{mode}_aux_scaling.npz',mean=az.mean,std=az.std)
            print(arm,protocol,seed,mode,model_metrics[mode],flush=True)
        for mode,pred in [('no_change',np.zeros_like(a['delta'][te])),('train_mean',np.tile(np.nanmean(a['delta'][tr],0),(len(te),1)))]:
            table=score_table(a['delta'][te,:primary_count],pred[:,:primary_count],groups[te]);table.groupby('drug_group').mean(numeric_only=True).to_csv(folder/f'{mode}_test_drugs.csv')
        np.savez_compressed(folder/'test_predictions.npz',truth=a['delta'][te],control=a['control'][te],test_indices=te,**preds)
        write_json(folder/'metrics.json',model_metrics);summaries.append(model_metrics)
    # Seed-average paired per-drug comparison, resampled at drug level.
    errors={m:pd.concat([pd.read_csv(out/f'seed_{s}'/f'{m}_test_drugs.csv').set_index('drug_group').delta_mse for s in seeds],axis=1).mean(axis=1) for m in ['single','capacity','cross','shuffled']}
    rng=np.random.default_rng(20261126);result={}
    for ref in ['single','capacity','shuffled']:
        paired=pd.concat([errors[ref],errors['cross']],axis=1).dropna().to_numpy()
        ix=rng.integers(0,len(paired),(2000,len(paired)))
        gain=1-paired[ix,1].mean(1)/paired[ix,0].mean(1)
        result[ref]={'cross_mse_reduction':float(1-paired[:,1].mean()/paired[:,0].mean()),'paired_drug_bootstrap_95ci':np.quantile(gain,[.025,.975]).tolist(),'n_drugs':len(paired)}
    write_json(out/'comparison.json',result)
    write_json(out/'run_config.json',{'arm':arm,'protocol':protocol,'device':device,'torch':torch.__version__,'epochs_max':epochs,'seeds':seeds,'train':len(tr),'validation':len(va),'test':len(te),'status':'smoke_only' if epochs<100 else 'exploratory_experiment','test_previously_used':True})

def main():
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--data',type=Path,default=ROOT/'data/chemcpa-crossomics-2026-11-26');parser.add_argument('--out',type=Path,default=ROOT/'reports/chemcpa-crossomics-2026-11-26')
    parser.add_argument('--arm',choices=['rna','protein','both'],default='both');parser.add_argument('--epochs',type=int,default=200);parser.add_argument('--seeds',nargs='+',type=int,default=[20261126,20261127,20261128]);parser.add_argument('--device',choices=['cpu','cuda'],default='cuda');parser.add_argument('--protocol',choices=['drug_holdout','pool_holdout'],default='drug_holdout');args=parser.parse_args()
    if args.action=='prepare':
        prepare(args.data);prepare(args.data/'pool_holdout','pool_holdout')
    else:
        for arm in (['rna','protein'] if args.arm=='both' else [args.arm]):run(args.data,args.out,arm,args.epochs,args.seeds,args.device,args.protocol)

if __name__=='__main__':main()
