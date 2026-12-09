"""Versioned ProCan basal RNA -> protein audit and CPU Ridge experiment."""
from pathlib import Path
import argparse
import csv
import io
import json
import os
import re
import sys
import time
import zipfile
# Bound CPU usage for a laptop; these are set before importing BLAS.
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
os.environ.setdefault('OMP_NUM_THREADS', '4')
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/procan-task2'
OUT = ROOT / 'reports/procan-task2-2026-11-20'


def canonical(value):
    name = re.sub(r'[^A-Z0-9]', '', str(value).upper())
    return {'M231': 'MDAMB231', 'M468': 'MDAMB468', 'ZR75': 'ZR751'}.get(name, name)


def resolve_name(key, official_names, alias_lookup):
    exact = sorted(i for i,name in official_names.items() if canonical(name)==key)
    return exact or sorted(alias_lookup.get(key,set()))


def paired_ids(rna_ids, protein_ids):
    if len(set(rna_ids)) != len(rna_ids) or len(set(protein_ids)) != len(protein_ids):
        raise ValueError('Duplicate model ID; do not create Cartesian pairs')
    return sorted(set(rna_ids) & set(protein_ids))


def masked_metrics(y, pred, baseline):
    mask = np.isfinite(y)
    if not np.isfinite(pred[mask]).all():raise ValueError('Nonfinite prediction')
    n = mask.sum(0)
    truth = np.where(mask,y,0.)
    fitted = np.where(mask,pred,0.)
    denom = np.maximum(n,1)
    error = np.where(mask,truth-fitted,0.)
    mse = (error**2).sum(0)/denom
    base_mse = np.where(mask,(truth-baseline)**2,0.).sum(0)/denom
    yc = np.where(mask,truth-truth.sum(0)/denom,0.)
    pc = np.where(mask,fitted-fitted.sum(0)/denom,0.)
    vy = (yc**2).sum(0);vp=(pc**2).sum(0)
    with np.errstate(divide='ignore',invalid='ignore'):
        r2 = 1-mse*n/vy
        pearson = (yc*pc).sum(0)/np.sqrt(vy*vp)
        improvement = 1-mse/base_mse
    return pd.DataFrame(dict(n_observed=n,mse=mse,baseline_mse=base_mse,
        r2=r2,pearson=pearson,mse_improvement=improvement))


def ridge_predict(x, y, xt, alpha):
    xm=x.mean(0);ym=y.mean(0);xc=x-xm
    weights=np.linalg.solve(xc@xc.T+alpha*np.eye(len(x)),y-ym)
    return (xt-xm)@xc.T@weights+ym


def annotate_metrics(proteins, metrics):
    out=pd.concat([proteins.rename(columns={'n_observed':'n_observed_in_paired_cohort'}).reset_index(drop=True),
                   metrics.reset_index(drop=True)],axis=1)
    assert out.columns.is_unique
    return out


def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    processed = DATA / 'processed'
    processed.mkdir(exist_ok=True)
    raw = DATA / 'raw'
    annotations = pd.read_csv(raw / 'model_list_20261013.csv').set_index('model_id')
    assert annotations.index.is_unique
    with zipfile.ZipFile(raw / 'Proteomics_20250211.zip') as z:
        with z.open('Protein_matrix_averaged_20250211.tsv') as f:
            reader = csv.reader(io.TextIOWrapper(f), delimiter='\t')
            proteins = next(reader)[2:]
            symbols = next(reader)[2:]
        with z.open('Protein_matrix_averaged_20250211.tsv') as f:
            p = pd.read_csv(f, sep='\t', skiprows=3, header=None)
    protein_names = p.iloc[:, 0].to_numpy()
    protein_ids = p.iloc[:, 1].tolist()
    y = p.iloc[:, 2:].to_numpy(dtype=np.float32)
    del p
    assert len(set(proteins)) == len(proteins)
    print('Protein matrix', y.shape, flush=True)
    with zipfile.ZipFile(raw / 'rnaseq_merged_20260323.zip') as z:
        member = 'rnaseq_merged_rsem_tpm_20260323.csv'
        with z.open(member) as f:
            reader = csv.reader(io.TextIOWrapper(f))
            rna_ids = next(reader)[3:]
            rna_names = next(reader)[3:]
            rna_sources = next(reader)[3:]
        ids = paired_ids(rna_ids, protein_ids)
        positions = [rna_ids.index(i) for i in ids]
        usecols = [0, 1, 2] + [i+3 for i in positions]
        # usecols follow file order, which is SIDM-sorted; verify instead of assuming.
        assert positions == sorted(positions)
        with z.open(member) as f:
            frame = pd.read_csv(f, skiprows=4, header=None, usecols=usecols,
                                dtype={i:np.float32 for i in usecols[3:]})
    genes = frame.iloc[:, :3].copy()
    genes.columns = ['gene_symbol', 'ensembl_gene_id', 'gene_id']
    assert genes.gene_id.is_unique
    x = frame.iloc[:, 3:].to_numpy(dtype=np.float32).T.copy()
    del frame
    ypos = [protein_ids.index(i) for i in ids]
    y = y[ypos]
    ss = annotations.loc[ids].copy()
    ss['rna_source'] = [rna_sources[rna_ids.index(i)] for i in ids]
    ss['rna_matrix_name'] = [rna_names[rna_ids.index(i)] for i in ids]
    ss['protein_matrix_name'] = protein_names[ypos]
    ss['n_proteins_observed'] = np.isfinite(y).sum(1)
    ss['n_rna_finite'] = np.isfinite(x).sum(1)
    ss['n_rna_positive'] = (x > 0).sum(1)
    ss['rna_missing_fraction'] = np.isnan(x).mean(1)
    # RNA sources have different annotation universes: all Broad rows have 36439
    # assayed genes, all Sanger rows have 40876. Do not score structural missing
    # genes as failed sample measurements. Train-only feature filtering follows.
    ss['numeric_qc_pass'] = ((ss.n_proteins_observed >= 2000) &
        (ss.n_rna_positive >= 5000) & (ss.n_rna_finite >= 10000) &
        (~np.isinf(x).any(1)) & (~np.isinf(y).any(1)))
    treatment = ss.model_treatment.fillna('').str.strip()
    ss['baseline_model_eligible'] = treatment.isin(['', 'Unknown'])
    ss['eligible'] = ss.numeric_qc_pass & ss.baseline_model_eligible & ss.model_type.eq('Cell Line')
    # Connect all current annotations by patient and parent; relatives cannot cross splits.
    parent = {i:i for i in annotations.index}
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    def union(a,b):
        a,b = find(a),find(b)
        parent[max(a,b)] = min(a,b)
    for _, group in annotations.dropna(subset=['patient_id']).groupby('patient_id'):
        for i in group.index[1:]: union(group.index[0],i)
    for i, row in annotations.iterrows():
        if pd.notna(row.parent_id) and row.parent_id in parent: union(i,row.parent_id)
    ss['group_id'] = [find(i) for i in ss.index]
    ptds = pd.read_excel(ROOT / 'baseline/proteintalks/01_sample_info.xlsx')
    ptds_names = sorted(ptds.Cell_Line.dropna().unique())
    lookup = {}
    for i,row in annotations.iterrows():
        names = [row.model_name] + re.split(r'[;,|]',str(row.synonyms))
        if pd.notna(row.CCLE_ID): names.append(row.CCLE_ID.split('_')[0])
        for name in names:
            if pd.notna(name) and name != 'nan':lookup.setdefault(canonical(name),set()).add(i)
    overlaps = []
    for name in ptds_names:
        key = canonical(name)
        # Supplier suffix is retained in source label but maps to same cell-line identity.
        key = key.removesuffix('ATCC')
        matches = resolve_name(key, annotations.model_name.to_dict(), lookup)
        if len(matches)>1: raise ValueError(f'Ambiguous PTDS identity: {name}: {matches}')
        i = matches[0] if matches else None
        overlaps.append(dict(ptds_label=name,canonical_name=key,model_id=i,
            annotation_name=annotations.at[i,'model_name'] if i else '',
            protein_available=i in protein_ids,rna_available=i in rna_ids,
            paired=i in ids,eligible=bool(ss.at[i,'eligible']) if i in ids else False))
    overlap = pd.DataFrame(overlaps)
    overlap.to_csv(OUT/'ptds_overlap.csv',index=False,encoding='utf-8-sig')
    held_groups = set(ss.loc[ss.index.isin(overlap.model_id.dropna()),'group_id'])
    ss['ptds_related_holdout'] = ss.group_id.isin(held_groups)
    ss.to_csv(processed/'paired_samples.csv',encoding='utf-8-sig')
    ss.loc[~ss.eligible].to_csv(OUT/'excluded_samples.csv',encoding='utf-8-sig')
    genes.to_csv(processed/'rna_genes.csv',index=False)
    pd.DataFrame({'uniprot_id':proteins,'symbol':symbols,'n_observed':np.isfinite(y).sum(0)}).to_csv(processed/'proteins.csv',index=False)
    np.save(processed/'rna_log2tpm.npy',x)
    np.save(processed/'protein_intensity.npy',y)
    summary=dict(protein_models=len(protein_ids),rna_models=len(rna_ids),paired_models=len(ids),
        rna_features=x.shape[1],protein_features=y.shape[1],numeric_qc_pass=int(ss.numeric_qc_pass.sum()),
        eligible_models=int(ss.eligible.sum()),eligible_groups=int(ss.loc[ss.eligible,'group_id'].nunique()),
        rna_source_counts=ss.rna_source.value_counts().to_dict(),
        eligible_rna_source_counts=ss.loc[ss.eligible,'rna_source'].value_counts().to_dict(),
        excluded_model_treatment=ss.loc[~ss.baseline_model_eligible,'model_treatment'].value_counts().to_dict(),
        ptds_labels=len(overlap),ptds_unique_matched_models=int(overlap.model_id.nunique()),
        ptds_paired_unique_models=int(overlap.loc[overlap.paired,'model_id'].nunique()),
        ptds_eligible_unique_models=int(overlap.loc[overlap.eligible,'model_id'].nunique()),
        x_bytes=x.nbytes,y_bytes=y.nbytes,
        rna_range=[float(np.nanmin(x)),float(np.nanmax(x))],
        protein_range=[float(np.nanmin(y)),float(np.nanmax(y))],
        protein_sample_coverage_quantiles=np.quantile(ss.n_proteins_observed,[0,.25,.5,.75,1]).tolist(),
        pairing_level='cell-line identity across assays; not same biospecimen',
        sample_qc='>=2000 measured proteins; >=5000 positive RNA genes; >=10000 finite RNA genes; no infinity',
        treatment_rule='exclude nonempty known model_treatment; Unknown retained, no induced assay perturbation')
    (OUT/'qc_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2),flush=True)


def train():
    """Pilot: fixed train/validation/test groups; no refit after tuning."""
    start=time.perf_counter()
    processed=DATA/'processed'
    run=OUT/'ridge_cpu_pilot'
    run.mkdir(exist_ok=True)
    ss=pd.read_csv(processed/'paired_samples.csv',index_col='model_id')
    x=np.load(processed/'rna_log2tpm.npy',mmap_mode='r')
    y=np.load(processed/'protein_intensity.npy',mmap_mode='r')
    genes=pd.read_csv(processed/'rna_genes.csv')
    proteins=pd.read_csv(processed/'proteins.csv')
    seed=20261120
    eligible=ss.eligible.to_numpy()
    held=ss.ptds_related_holdout.to_numpy() & eligible
    groups=np.array(sorted(ss.loc[eligible & ~held,'group_id'].unique()))
    rng=np.random.default_rng(seed);rng.shuffle(groups)
    ntest=int(np.ceil(.2*len(groups)));nval=int(np.ceil(.2*(len(groups)-ntest)))
    test_groups=set(groups[:ntest]);val_groups=set(groups[ntest:ntest+nval]);train_groups=set(groups[ntest+nval:])
    assert not(test_groups&train_groups or val_groups&train_groups or test_groups&val_groups)
    ss['split']='excluded'
    for name, gs in [('train',train_groups),('validation',val_groups),('test',test_groups)]:
        ss.loc[eligible & ss.group_id.isin(gs),'split']=name
    ss.loc[held,'split']='ptds_holdout'
    ss.to_csv(run/'splits.csv',encoding='utf-8-sig')
    idx={s:np.flatnonzero(ss.split.eq(s)) for s in ['train','validation','test','ptds_holdout']}
    xt=np.asarray(x[idx['train']])
    coverage=np.isfinite(xt).mean(0)
    # Structural source-only features are excluded by training coverage, not imputed.
    candidate=np.flatnonzero(coverage>=.99)
    variance=np.nanvar(xt[:,candidate],axis=0)
    expressed=(xt[:,candidate]>0).mean(0)
    candidate=candidate[(variance>1e-8)&(expressed>=.1)]
    variance=np.nanvar(xt[:,candidate],axis=0)
    features=candidate[np.argsort(-variance,kind='stable')[:5000]]
    xx=xt[:,features].astype(np.float64)
    median=np.nanmedian(xx,axis=0)
    xx=np.where(np.isfinite(xx),xx,median)
    xm=xx.mean(0);xs=xx.std(0)
    assert (xs>0).all()
    xx=(xx-xm)/xs
    complete_targets=np.flatnonzero(np.isfinite(y[idx['train']]).all(0))
    targets=complete_targets[np.var(y[np.ix_(idx['train'],complete_targets)],axis=0)>1e-8]
    yy=np.asarray(y[np.ix_(idx['train'],targets)],dtype=np.float64)
    ym=yy.mean(0);ys=yy.std(0)
    print('SPLITS', {k:len(v) for k,v in idx.items()},'RNA',len(features),'PROTEINS',len(targets),flush=True)
    assert len(targets)>100 and len(features)>100
    def transform(rows):
        a=np.asarray(x[np.ix_(rows,features)],dtype=np.float64)
        return (np.where(np.isfinite(a),a,median)-xm)/xs
    # Spectral dual Ridge: exactly equivalent to primal L2 regression with intercept.
    eigen_start=time.perf_counter()
    eigenvalues,eigenvectors=np.linalg.eigh(xx@xx.T)
    eigenvalues=np.maximum(eigenvalues,0.)
    projected=eigenvectors.T@(yy-ym)
    xv=transform(idx['validation'])
    kv=(xv@xx.T)@eigenvectors
    yv=np.asarray(y[np.ix_(idx['validation'],targets)],dtype=np.float64)
    alphas=[1.,10.,100.,1000.,10000.,100000.]
    scores=[]
    for a in alphas:
        pred=kv@(projected/(eigenvalues[:,None]+a))+ym
        m=masked_metrics(yv,pred,ym)
        score=float(np.mean(m.mse.to_numpy()/ys**2))
        scores.append(dict(alpha=a,validation_macro_training_variance_scaled_mse=score))
    selected=min(scores,key=lambda v:v['validation_macro_training_variance_scaled_mse'])['alpha']
    pd.DataFrame(scores).to_csv(run/'alpha_validation.csv',index=False)
    dual=eigenvectors@(projected/(eigenvalues[:,None]+selected))
    coeff=xx.T@dual
    np.savez_compressed(run/'ridge_model.npz',coefficient=coeff,rna_median=median,
        rna_mean=xm,rna_std=xs,protein_mean=ym,protein_std=ys,
        rna_feature_indices=features,protein_target_indices=targets,alpha=selected)
    genes.iloc[features].to_csv(run/'selected_rna_genes.csv',index=False)
    proteins.iloc[targets].to_csv(run/'selected_proteins.csv',index=False)
    summaries={}
    sys.path.append(str(ROOT/'tmp/rna24_deps'))
    from scipy.stats import spearmanr
    for name in ['validation','test','ptds_holdout']:
        rows=idx[name]
        if not len(rows):continue
        obs=np.asarray(y[np.ix_(rows,targets)],dtype=np.float64)
        predictions=transform(rows)@coeff+ym
        metrics=masked_metrics(obs,predictions,ym)
        metrics['spearman']=[float(spearmanr(obs[np.isfinite(obs[:,j]),j],predictions[np.isfinite(obs[:,j]),j]).statistic)
            if np.isfinite(obs[:,j]).sum()>=3 and np.nanstd(obs[:,j])>0 else np.nan for j in range(len(targets))]
        metrics['baseline_r2']=1-metrics.baseline_mse.to_numpy()/np.nanvar(obs,axis=0)
        metrics=annotate_metrics(proteins.iloc[targets],metrics)
        metrics.to_csv(run/f'{name}_per_protein.csv',index=False)
        np.savez_compressed(run/f'{name}_predictions.npz',model_ids=ss.index.to_numpy()[rows].astype(str),
            uniprot_ids=proteins.uniprot_id.to_numpy()[targets].astype(str),observed=obs,
            predicted=predictions,training_mean=ym,training_std=ys)
        valid=metrics.n_observed>=3
        summaries[name]=dict(n_models=len(rows),n_proteins=len(targets),n_scored_proteins=int(valid.sum()),
            observed_fraction=float(np.isfinite(obs).mean()),
            median_pearson=float(metrics.loc[valid,'pearson'].median()),
            median_spearman=float(metrics.loc[valid,'spearman'].median()),
            median_r2=float(metrics.loc[valid,'r2'].median()),
            mean_r2=float(metrics.loc[valid,'r2'].mean()),
            median_baseline_r2=float(metrics.loc[valid,'baseline_r2'].median()),
            macro_mse=float(metrics.loc[valid,'mse'].mean()),
            macro_baseline_mse=float(metrics.loc[valid,'baseline_mse'].mean()),
            relative_macro_mse_reduction=float(1-metrics.loc[valid,'mse'].mean()/metrics.loc[valid,'baseline_mse'].mean()),
            fraction_proteins_better_than_mean=float((metrics.loc[valid,'mse']<metrics.loc[valid,'baseline_mse']).mean()))
    for source in ['Broad','Sanger']:
        rows=idx['test'][ss.iloc[idx['test']].rna_source.eq(source).to_numpy()]
        if len(rows)<3:continue
        obs=np.asarray(y[np.ix_(rows,targets)],dtype=float)
        m=masked_metrics(obs,transform(rows)@coeff+ym,ym)
        summaries['test_'+source]=dict(n_models=len(rows),median_pearson=float(m.pearson.median()),
            median_r2=float(m.r2.median()),relative_macro_mse_reduction=float(1-m.mse.mean()/m.baseline_mse.mean()))
    config=dict(seed=seed,split_counts=ss.split.value_counts().to_dict(),train_groups=len(train_groups),
        validation_groups=len(val_groups),test_groups=len(test_groups),
        n_rna_features=len(features),n_protein_targets=len(targets),selected_alpha=selected,
        alpha_grid=alphas,rna_preprocessing='already log2(TPM+1); train coverage>=99%, >=10% positive, top5000 variance; train median and zscore',
        target_panel='100% observed in training rows and variable; all test labels scored with missing mask',
        tuning='single fixed internal validation; mean per-protein MSE / training variance; no test-driven changes, no refit',
        group_rule='connected components from patient_id and parent_id; PTDS groups reserved',
        model='ordinary multivariate Ridge with intercept, dual spectral solution, no PCA; CPU numpy',
        paired_state='same cell-line identity across studies, not same specimen',
        elapsed_seconds=round(time.perf_counter()-start,2),linear_algebra_and_evaluation_seconds=round(time.perf_counter()-eigen_start,2),
        numpy_version=np.__version__,pandas_version=pd.__version__,python_version=sys.version,
        cpu_threads=os.environ.get('OPENBLAS_NUM_THREADS'))
    (run/'config.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    (run/'metrics_summary.json').write_text(json.dumps(summaries,indent=2),encoding='utf-8')
    print(json.dumps(dict(config=config,metrics=summaries),indent=2),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage', choices=['prepare','train'])
    args=parser.parse_args()
    if args.stage=='prepare':prepare()
    else:train()
