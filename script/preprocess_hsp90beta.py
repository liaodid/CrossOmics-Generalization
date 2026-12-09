"""Reproducible HSP90beta QC and preprocessing; no transcriptomic inputs.

Released modified-sequence counts are a documented proxy, NOT precursor counts.
Training base stops before condition-fitted quadratic correction.
"""
import argparse, hashlib, itertools, json, pathlib, sys, warnings
import numpy as np
import pandas as pd

PROJECT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT/'tmp/hsp90_qc_deps'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def save(df, path):
    df.to_csv(path, sep='\t', index=True, na_rep='NaN', float_format='%.10g')

def base_process(q, counts=None):
    valid=np.isfinite(q)&(q>0)
    if counts is not None: valid &= counts>=2
    x=np.log2(q.where(valid))
    med=x.median(axis=0,skipna=True)
    return x.subtract(med,axis=1),med

def aggregate(x, meta):
    vals={};counts={}
    for sid,g in meta.groupby('biological_sample_id',sort=False):
        sub=x[g.run_id]
        vals[sid]=sub.mean(axis=1,skipna=True)
        counts[sid]=sub.notna().sum(axis=1)
    return pd.DataFrame(vals),pd.DataFrame(counts,dtype='uint8')

def quadratic(bio,bmeta,cell):
    out=bio.copy();fits=[]
    control=bio[bmeta.index[bmeta.drug=='DMSO']].mean(axis=1)
    for drug in ['NDNB1','NDNB1182']:
        ids=bmeta.index[bmeta.drug==drug]
        y=bio[ids].mean(axis=1);ok=control.notna()&y.notna()
        x=control[ok].to_numpy();yy=y[ok].to_numpy()
        c,b,a=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x,x*x]),yy,rcond=None)[0]
        v=bio[ids].to_numpy();disc=b*b-4*a*(c-v)
        with np.errstate(invalid='ignore',divide='ignore'):
            transformed=(-b+np.sqrt(disc))/(2*a)
        transformed[~np.isfinite(transformed)]=np.nan
        out.loc[:,ids]=transformed
        pred=a*x*x+b*x+c
        fits.append(dict(cell_line=cell,drug=drug,a=a,b=b,c=c,fit_proteins=int(ok.sum()),
                         fit_r_squared=1-np.sum((yy-pred)**2)/np.sum((yy-yy.mean())**2),
                         negative_discriminant=int(np.sum((disc<0)&np.isfinite(v))),
                         new_missing=int(np.sum(np.isfinite(v)&~np.isfinite(transformed))),
                         derivative_min_on_fitted_control=float(np.min(2*a*x+b)),
                         applied_to='treated biological samples only; DMSO unchanged'))
    return out,fits

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=pathlib.Path,
        default=PROJECT/'data/breast-hsp90beta-reynolds2025/processed/20261109')
    args=ap.parse_args();root=PROJECT/'data/breast-hsp90beta-reynolds2025';out=args.output
    for sub in ['training_base','paper_reference','qc','provenance']: (out/sub).mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(root/'prepared/sample_metadata_135_runs.csv')
    assert len(meta)==135 and meta.run_id.is_unique
    assert meta.groupby('biological_sample_id').size().eq(3).all()
    assert meta.groupby(['cell_line','drug']).biological_sample_id.nunique().eq(5).all()
    bmeta=meta.drop_duplicates('biological_sample_id').set_index('biological_sample_id')[
        ['cell_line','drug','drug_concentration_uM','duration_h','biological_replicate','sample_type']].copy()
    bmeta.index.name='sample_id';bmeta['n_technical_runs']=3
    bmeta['control_pool_id']=bmeta.cell_line+'_DMSO_24h'
    bmeta['evidence_filter']='modified_sequences_ge2_proxy_NOT_precursors'
    bmeta['value_scale']='log2_quantity_minus_run_median_then_mean_technical'
    bmeta['source_dataset']='PXD057678'
    for sid,g in meta.groupby('biological_sample_id',sort=False):
        bmeta.loc[sid,'source_run_ids']=';'.join(g.run_id)
    allbio=[];allcounts=[];allquad=[];runqc=[];techpairs=[];biopairs=[];fits=[];summary=[];sensitivity=[];checks=[]
    fig,axes=plt.subplots(3,3,figsize=(16,12),layout='constrained')
    colors={'DMSO':'#65758B','NDNB1':'#D27637','NDNB1182':'#2F8199'}
    cells=['MCF-10A','MDA-MB-231','MDA-MB-468']
    for ci,cell in enumerate(cells):
        cm=meta[meta.cell_line==cell].copy();bm=bmeta[bmeta.cell_line==cell]
        source=root/'raw/quantification'/cm.quantification_source.iloc[0]
        d=pd.read_csv(source,sep='\t')
        assert not d.duplicated(['R.FileName','PG.ProteinAccessions']).any()
        q=d.pivot(index='PG.ProteinAccessions',columns='R.FileName',values='PG.Quantity').reindex(columns=cm.run_id)
        cnt=d.pivot(index='PG.ProteinAccessions',columns='R.FileName',values='PG.NrOfModifiedSequencesIdentified').reindex_like(q)
        assert q.columns.notna().all() and q.shape[1]==45
        norm,med=base_process(q,cnt);bio,support=aggregate(norm,cm)
        # Drop only all-missing rows, never select on differential expression.
        keep=bio.notna().any(axis=1);bio=bio.loc[keep];support=support.loc[keep]
        paper,cellfits=quadratic(bio,bm,cell);fits.extend(cellfits)
        allbio.append(bio);allcounts.append(support);allquad.append(paper)
        save(bio.T,out/'training_base'/f'{cell}_samples_by_protein.tsv')
        save(paper.T,out/'paper_reference'/f'{cell}_quadratic_samples_by_protein.tsv')
        save(norm,out/'qc'/f'{cell}_normalized_technical_runs.tsv')
        cor=norm.corr(min_periods=100)
        save(cor,out/'qc'/f'{cell}_technical_run_correlations.tsv')
        pcorr=bio.corr(min_periods=100)
        for sid,g in cm.groupby('biological_sample_id',sort=False):
            for r1,r2 in itertools.combinations(g.run_id,2):
                common=norm[[r1,r2]].dropna()
                techpairs.append(dict(sample_id=sid,cell_line=cell,drug=g.drug.iloc[0],run_1=r1,run_2=r2,
                                      n_common=len(common),pearson_r=float(cor.loc[r1,r2]),
                                      spearman_r=float(common.rank().corr().iloc[0,1])))
            z=2**norm[g.run_id]
            cv=z.std(axis=1,ddof=1)/z.mean(axis=1)
            bmeta.loc[sid,'technical_median_cv']=cv.median()
            bmeta.loc[sid,'technical_pair_min_r']=min(x['pearson_r'] for x in techpairs if x['sample_id']==sid)
            bmeta.loc[sid,'n_observed_protein_groups']=int(bio[sid].notna().sum())
            bmeta.loc[sid,'n_proteins_supported_by_2plus_runs']=int((support[sid]>=2).sum())
            bmeta.loc[sid,'n_proteins_supported_by_1_run']=int((support[sid]==1).sum())
        for drug,g in bm.groupby('drug'):
            for s1,s2 in itertools.combinations(g.index,2):
                biopairs.append(dict(cell_line=cell,drug=drug,sample_1=s1,sample_2=s2,
                                     n_common=int(bio[[s1,s2]].notna().all(axis=1).sum()),pearson_r=float(pcorr.loc[s1,s2])))
        observed=norm.notna().sum();coverage_median=float(observed.median())
        mad=float((observed-coverage_median).abs().median())
        for _,r in cm.iterrows():
            run=r.run_id;raw=q[run];filt=norm[run]
            pairs=[p['pearson_r'] for p in techpairs if run in (p['run_1'],p['run_2'])]
            reasons=[]
            if mad>0 and observed[run]<coverage_median-3*1.4826*mad:reasons.append('low_coverage_3MAD_within_cell')
            if min(pairs)<0.90:reasons.append('technical_pair_r_below_0.90')
            runqc.append(dict(run_id=run,sample_id=r.biological_sample_id,cell_line=cell,drug=r.drug,
                              raw_observed=int(raw.notna().sum()),nonpositive=int((raw<=0).sum()),
                              nonfinite_nonmissing=int((raw.notna()&~np.isfinite(raw)).sum()),
                              low_sequence_count_masked=int((raw.notna()&(cnt[run]<2)).sum()),
                              filtered_observed=int(filt.notna().sum()),filtered_missing_fraction=float(filt.isna().mean()),
                              log2_median_subtracted=float(med[run]),post_center_median=float(filt.median()),
                              technical_min_r=min(pairs),qc_flags=';'.join(reasons),excluded=False))
        # Quantify sensitivity to unavailable precursor counts without calling the proxy exact.
        unfiltered,_=base_process(q);unfiltered_bio,_=aggregate(unfiltered,cm)
        delta=(bio-unfiltered_bio.reindex_like(bio)).abs().stack()
        sensitivity.append(dict(cell_line=cell,raw_bio_observed=int(unfiltered_bio.notna().sum().sum()),
                                proxy_bio_observed=int(bio.notna().sum().sum()),
                                median_abs_change_shared_values=float(delta.median()),p95_abs_change=float(delta.quantile(.95))))
        summary.append(dict(cell_line=cell,input_protein_groups=len(q),retained_protein_groups=len(bio),
                            biological_samples=15,technical_runs=45,raw_missing_fraction=float(q.isna().to_numpy().mean()),
                            filtered_run_missing_fraction=float(norm.isna().to_numpy().mean()),
                            merged_missing_fraction=float(bio.isna().to_numpy().mean()),
                            merged_observed=int(bio.notna().sum().sum()),
                            complete_in_all_15=int(bio.notna().all(axis=1).sum()),
                            technical_r_median=float(np.median([x['pearson_r'] for x in techpairs if x['cell_line']==cell])),
                            technical_r_min=float(min(x['pearson_r'] for x in techpairs if x['cell_line']==cell))))
        # Independent checks of all grouped means and centered medians.
        assert np.nanmax(np.abs(norm.median().to_numpy()))<1e-10
        for sid,g in cm.groupby('biological_sample_id',sort=False):
            arr=norm.loc[bio.index,g.run_id].to_numpy();n=np.isfinite(arr).sum(axis=1)
            expected=np.divide(np.nansum(arr,axis=1),n,out=np.full(len(arr),np.nan),where=n>0)
            np.testing.assert_allclose(bio[sid],expected,equal_nan=True,atol=1e-12)
            np.testing.assert_array_equal(support[sid],n)
        for drug in ['NDNB1','NDNB1182']:
            f=next(x for x in cellfits if x['drug']==drug);ids=bm.index[bm.drug==drug]
            inv=paper[ids].to_numpy();orig=bio[ids].to_numpy();valid=np.isfinite(inv)&np.isfinite(orig)
            np.testing.assert_allclose((f['a']*inv*inv+f['b']*inv+f['c'])[valid],orig[valid],atol=1e-8)
        np.testing.assert_allclose(paper[bm.index[bm.drug=='DMSO']],bio[bm.index[bm.drug=='DMSO']],equal_nan=True)
        checks.append(dict(cell_line=cell,checks='median_zero; grouped_means; support_counts; quadratic_inverse; unchanged_controls',passed=True))
        ax=axes[ci,0];xs=np.arange(45)
        ax.bar(xs,norm.notna().sum().to_numpy(),color=[colors[x] for x in cm.drug],width=.85)
        ax.set(title=cell+' | retained proteins per run',xlabel='Technical run (metadata order)',ylabel='Protein groups')
        ax=axes[ci,1]
        for di,drug in enumerate(colors):
            vals=[p['pearson_r'] for p in techpairs if p['cell_line']==cell and p['drug']==drug]
            ax.scatter(np.full(len(vals),di)+np.linspace(-.13,.13,len(vals)),vals,color=colors[drug],s=22)
        ax.axhline(.90,color='#B04141',linestyle='--',linewidth=1);ax.set_xticks(range(3),list(colors),rotation=20)
        ax.set(title='Within-sample technical correlations',ylabel='Pearson r',ylim=(min(.85,min(p['pearson_r'] for p in techpairs if p['cell_line']==cell)-.02),1.005))
        ax=axes[ci,2];complete=bio.dropna();a=complete.T.to_numpy();std=a.std(axis=0,ddof=1);a=a[:,std>0]
        a=(a-a.mean(axis=0))/a.std(axis=0,ddof=1);u,s,v=np.linalg.svd(a,full_matrices=False);scores=u[:,:2]*s[:2];expl=s*s/np.sum(s*s)
        for di,drug in enumerate(colors):
            take=bm.drug.to_numpy()==drug
            ax.scatter(scores[take,0],scores[take,1],label=drug,color=colors[drug],s=32)
        for j,sid in enumerate(bio.columns):ax.annotate(sid,(scores[j,0],scores[j,1]),fontsize=7,xytext=(3,3),textcoords='offset points')
        ax.margins(x=.18,y=.15)
        ax.set(title=f'Biological replicates PCA ({len(complete)} complete groups)',xlabel=f'PC1 ({expl[0]:.1%})',ylabel=f'PC2 ({expl[1]:.1%})')
        if ci==0:ax.legend(fontsize=8)
        print(json.dumps(summary[-1]),flush=True)
    fig.suptitle('HSP90beta proteomics QC | 24 h | modified-sequence >=2 proxy filter',fontsize=16)
    fig.savefig(out/'qc/QC_overview.png',dpi=170);plt.close(fig)
    # Exact accession-group identifiers only; no unsupported gene mapping or protein-group collapsing.
    union=pd.concat(allbio,axis=1).reindex(columns=bmeta.index).sort_index()
    support=pd.concat(allcounts,axis=1).reindex(index=union.index,columns=bmeta.index).fillna(0).astype('uint8')
    paper=pd.concat(allquad,axis=1).reindex(index=union.index,columns=bmeta.index)
    X=union.T;X.index.name='sample_id';X.columns.name='protein_group'
    save(X,out/'training_base/protein_log2_median_biorep.tsv')
    save(support.T,out/'training_base/technical_support_counts.tsv')
    save(X.notna().astype('uint8'),out/'training_base/observed_mask.tsv')
    save(paper.T,out/'paper_reference/protein_quadratic_biorep.tsv')
    mask=X.notna().to_numpy();values=X.fillna(0).to_numpy(dtype='float32')
    np.savez_compressed(out/'training_base/training_arrays.npz',X=values,observed_mask=mask,
                        n_technical_observed=support.T.to_numpy(dtype='uint8'),
                        sample_ids=X.index.to_numpy(dtype=str),protein_ids=X.columns.to_numpy(dtype=str))
    feature=pd.DataFrame(index=union.index);feature.index.name='protein_group'
    feature['n_accessions']=feature.index.str.count(';')+1
    feature['n_biological_observed']=union.notna().sum(axis=1)
    for cell in cells:
        feature[cell+'_observed']=union[bmeta.index[bmeta.cell_line==cell]].notna().sum(axis=1)
    save(feature,out/'training_base/protein_features.tsv')
    bmeta['n_observed_union_features']=X.notna().sum(axis=1)
    flags=pd.DataFrame(runqc)
    for sid in bmeta.index:
        flagged=flags[(flags.sample_id==sid)&flags.qc_flags.ne('')]
        bmeta.loc[sid,'qc_flags']=';'.join(sorted(set(';'.join(flagged.qc_flags).split(';')))).strip(';')
    bmeta['included']=True;bmeta.to_csv(out/'sample_metadata.csv',encoding='utf-8-sig',index=True)
    meta.to_csv(out/'provenance/technical_to_biological_mapping.csv',encoding='utf-8-sig',index=False)
    for name,rows in [('run_qc',runqc),('technical_pair_qc',techpairs),('biological_pair_qc',biopairs),
                      ('dataset_qc_summary',summary),('quadratic_fits',fits),('filter_sensitivity',sensitivity),('validation_checks',checks)]:
        pd.DataFrame(rows).to_csv(out/'qc'/f'{name}.csv',index=False,encoding='utf-8-sig')
    audit={'date':'2026-11-09','shape':list(X.shape),'samples':45,'controls':15,'drug_treated':30,
           'missing_fraction_union':float((~mask).mean()),'complete_union_features':int(mask.all(axis=0).sum()),
           'flagged_runs':flags.loc[flags.qc_flags.ne(''),['run_id','qc_flags']].to_dict('records'),
           'excluded_runs':0,'proxy_filter_not_exact_paper':True,'quadratic_used_in_training_base':False,
           'imputation_performed':False,'transcriptome_alignment_performed':False,
           'sources':[{'file':str(p.relative_to(root)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                      for p in sorted((root/'raw/quantification').glob('*.tsv'))]+
                     [{'file':'prepared/sample_metadata_135_runs.csv','sha256':hashlib.sha256((root/'prepared/sample_metadata_135_runs.csv').read_bytes()).hexdigest()}],
           'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__}
    (out/'provenance/processing_manifest.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
    # Validate saved primary artifacts, not only in-memory objects.
    loaded=pd.read_csv(out/'training_base/protein_log2_median_biorep.tsv',sep='\t',index_col=0)
    assert list(loaded.index)==list(bmeta.index) and list(loaded.columns)==list(X.columns)
    np.testing.assert_allclose(loaded,X,equal_nan=True,rtol=1e-8,atol=1e-8)
    z=np.load(out/'training_base/training_arrays.npz',allow_pickle=False)
    np.testing.assert_array_equal(z['observed_mask'],mask)
    np.testing.assert_allclose(z['X'][mask],X.to_numpy()[mask],rtol=1e-6,atol=1e-6)
    assert np.isfinite(z['X']).all() and np.all(z['X'][~mask]==0)
    assert list(z['sample_ids'])==list(bmeta.index)
    print(json.dumps(audit,ensure_ascii=False),flush=True)

if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='invalid value encountered in cast')
        main()
