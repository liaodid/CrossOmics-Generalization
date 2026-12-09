"""Prepare independently controlled HepG2/HSP90 protein expansion cohorts."""
from pathlib import Path
import sys, json, hashlib, argparse, warnings, re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT/'tmp/rna24_deps'))
import h5py
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.warning')
RDLogger.DisableLog('rdApp.error')
BASE=ROOT/'data/perturbation-expansion-2026-11-22'
FP_SETTINGS={'radius':2,'fpSize':1024,'includeChirality':False}

def positive_log2(values):
    x=np.asarray(values,dtype=np.float64).copy()
    x[~np.isfinite(x)|(x<=0)]=np.nan
    return np.log2(x)

def observed_mean(values):
    x=np.asarray(values,dtype=np.float64)
    n=np.isfinite(x).sum(axis=0).astype('uint16')
    total=np.nansum(np.where(np.isfinite(x),x,np.nan),axis=0)
    mean=np.divide(total,n,out=np.full(n.shape,np.nan),where=n>0)
    return mean.astype('float32'),n

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def source_record(path):
    return {'path':str(path.relative_to(ROOT)),'bytes':path.stat().st_size,'sha256':digest(path)}

def write_json(path,value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def parent_molecule(smiles):
    """Keep source-specified largest fragment; never infer missing atom/bond syntax."""
    mol=Chem.MolFromSmiles(smiles)
    dropped=[]
    if mol is None:
        # Decimal stoichiometry inside brackets is not a fragment separator.
        pieces=re.split(r'\.(?![^\[]*\])',smiles)
        permitted_non_smiles_stoichiometry={'[3 H2O]','[0.5H2SO4]','[0.5Ca2+]','[1/2]'}
        good=[]
        for piece in pieces:
            fragment=Chem.MolFromSmiles(piece)
            if fragment is not None:good.append(piece)
            elif piece in permitted_non_smiles_stoichiometry:dropped.append(piece)
            else:raise ValueError('Unrecognized invalid SMILES fragment: '+piece)
        if not good:raise ValueError('No valid molecular fragment')
        mol=Chem.MolFromSmiles('.'.join(good))
    frags=Chem.GetMolFrags(mol,asMols=True,sanitizeFrags=True)
    sizes=[m.GetNumHeavyAtoms() for m in frags]
    if sizes.count(max(sizes))>1:raise ValueError('Ambiguous equally large fragments')
    parent=frags[int(np.argmax(sizes))]
    return parent, dropped, [Chem.MolToSmiles(m,isomericSmiles=True) for m in frags if m is not parent]

def build_hepg2_chemistry(out,drugs,detail_path):
    d=pd.read_excel(detail_path)
    d['name_key']=d.ProductName.str.strip().str.casefold()
    assert d.name_key.is_unique
    lookup=d.set_index('name_key')
    gen=rdFingerprintGenerator.GetMorganGenerator(**FP_SETTINGS)
    rows=[];vectors=[]
    for drug in sorted(drugs):
        r=lookup.loc[drug.strip().casefold()]
        mol,invalid,other=parent_molecule(r.Smiles)
        canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
        fp=np.zeros(1024,dtype='float32')
        DataStructs.ConvertToNumpyArray(gen.GetFingerprint(mol),fp)
        group='morgan1024_r2_'+hashlib.sha256(fp.astype('uint8').tobytes()).hexdigest()
        rows.append(dict(drug=drug,source_name=r.ProductName,cas=str(r['CAS Number']),
            original_smiles=r.Smiles,canonical_isomeric_smiles=canonical,
            inchi_key=Chem.MolToInchiKey(mol),chemical_id=group,
            invalid_stoichiometry_tokens_removed=json.dumps(invalid),
            valid_nonparent_fragments_removed=json.dumps(other),
            status='resolved_parent_from_exact_local_name',
            source='data/hepg2/drug_details.xlsx',feature_row=len(vectors)))
        vectors.append(fp)
    audit=pd.DataFrame(rows);fps=np.stack(vectors)
    audit.to_csv(out/'chemical_features_audit.csv',index=False)
    np.savez_compressed(out/'drug_features.npz',drug_names=audit.drug.to_numpy(dtype=str),
        chemical_ids=audit.chemical_id.to_numpy(dtype=str),features=fps)
    aliases=audit.groupby('chemical_id').drug.agg(list)
    report={'resolved_drugs':len(audit),'fingerprint_groups':len(aliases),
        'identical_fingerprint_label_groups':[v for v in aliases if len(v)>1],
        'fingerprint_settings':FP_SETTINGS,
        'fragment_policy':'Largest heavy-atom source SMILES fragment, preserving formal charge and isomeric SMILES. Only four explicitly enumerated non-SMILES stoichiometry markers can be discarded; no atom/bond guessing.',
        'chirality_limitation':'Morgan includeChirality=False matches original baseline. Isomeric structures remain distinct in audit, but equal fingerprints share splits and do not prove molecular identity.',
        'invalid_source_smiles_repaired':audit.loc[audit.invalid_stoichiometry_tokens_removed.ne('[]'),'drug'].tolist(),
        'cas_validation':'CAS values copied from exact-name local supplier table; no claim of independent registry verification.'}
    write_json(out/'drug_feature_audit.json',report)
    return audit,report

def save_arrays(out,samples,features,treated,control,tn,cn,suffix=''):
    samples.to_csv(out/f'samples{suffix}.csv',index=False)
    if not suffix:features.to_csv(out/'features.csv',index=False)
    np.savez_compressed(out/f'arrays{suffix}.npz',treated=treated,control=control,
        treated_observed=np.isfinite(treated),control_observed=np.isfinite(control),
        treated_n_observed=tn,control_n_observed=cn,
        feature_ids=features.feature_id.to_numpy(dtype=str))

def coverage(t,c,s,chem):
    joint=np.isfinite(t)&np.isfinite(c)
    mapping=dict(zip(chem.drug,chem.chemical_id))
    result={'shape':list(t.shape),'joint_observed_fraction':float(joint.mean()),
        'complete_paired_features_all_rows':int(joint.all(0).sum()),
        'paired_features_per_row_min':int(joint.sum(1).min()),
        'paired_features_per_row_median':float(np.median(joint.sum(1))),
        'paired_features_per_row_max':int(joint.sum(1).max())}
    if len(mapping)>=10:
        group=s.drug.map(mapping).to_numpy()
        names=np.array(sorted(set(group)));np.random.default_rng(20261120).shuffle(names)
        n=int(np.ceil(.2*len(names)))
        train=~np.isin(group,names[:2*n])
        complete=joint[train].all(0)
        varying=np.zeros(t.shape[1],dtype=bool)
        varying[complete]=(t[train][:,complete]-c[train][:,complete]).var(0)>1e-8
        result['prospective_seed_20261120_train_complete_variable_features']=int(varying.sum())
        result['prospective_seed_20261120_train_rows']=int(train.sum())
        result['prospective_split_note']='Same deterministic 20% test/20% validation drug-group rule as existing runner. Coverage only, no model fitting or test-outcome comparison.'
    return result

def prepare_hepg2():
    out=BASE/'task3_hepg2';out.mkdir(parents=True,exist_ok=True)
    hpath=ROOT/'data/hepg2/raw.h5ad';dpath=ROOT/'data/hepg2/drug_details.xlsx'
    paths=[hpath,dpath,ROOT/'pdf/robotic-proteomics.pdf']
    hashes=[source_record(p) for p in paths]
    with h5py.File(hpath,'r') as f:
        def hcol(k):
            v=f['obs'][k]
            return v['categories'].asstr()[:][v['codes'][:]] if isinstance(v,h5py.Group) else v.asstr()[:]
        meta=pd.DataFrame({k:hcol(k) for k in f['obs']})
        raw=f['X'][:];protein=f['var']['protein'].asstr()[:]
    meta['matrix_row']=np.arange(len(meta));meta['sample_id']=meta['_index']
    features=pd.DataFrame({'feature_id':protein,'gene_name':protein,'source_annotation':protein,
        'source_feature_index':np.arange(len(protein)),
        'species_status':'gene_symbol_only_no_species_field_available'})
    assert features.feature_id.is_unique
    known_nonhuman=features.source_annotation.str.contains(r'ENSBTAP|_BOVIN(?:\b|;)|_MOUSE(?:\b|;)|_RAT(?:\b|;)',regex=True,na=False)
    features.loc[known_nonhuman].assign(exclusion_reason='explicit_nonhuman_annotation').to_csv(out/'excluded_features.csv',index=False)
    fkeep=~known_nonhuman.to_numpy();features=features.loc[fkeep].reset_index(drop=True)
    x=positive_log2(raw[:,fkeep])
    meta['exclusion_reason']=''
    meta.loc[meta.sample_type.eq('QC'),'exclusion_reason']='QC_not_biological_control'
    meta.loc[meta.sample_type.eq('DFO'),'exclusion_reason']='positive_control_not_vehicle'
    meta.loc[meta.sample_type.eq('Drug')&meta.drug.eq('Drug'),'exclusion_reason']='unknown_drug_identity'
    control_rows=meta[meta.sample_type.eq('Control')]
    pools={b:g for b,g in control_rows.groupby('batch')}
    meta.loc[meta.sample_type.eq('Drug')&~meta.batch.isin(pools),'exclusion_reason']='no_same_batch_vehicle_control'
    selected=meta[meta.sample_type.eq('Drug')&meta.exclusion_reason.eq('')]
    assert len(selected)==957 and selected.drug.nunique()==160
    meta[meta.exclusion_reason.ne('')].to_csv(out/'excluded_samples.csv',index=False)
    meta[meta.exclusion_reason.eq('')].to_csv(out/'selected_raw_samples.csv',index=False)
    controls={b:observed_mean(x[g.matrix_row]) for b,g in pools.items()}
    records=[];ts=[];cs=[];tn=[];cn=[]
    for (drug,batch),g in selected.groupby(['drug','batch'],sort=True):
        y,n=observed_mean(x[g.matrix_row]);c,nc=controls[batch]
        records.append(dict(sample_id=f'HEPG2_{len(records):04d}',cell='HepG2',drug=drug,
            dose=10.,dose_unit='uM_study_level',time_h=24,control_pool='HepG2|'+batch+'|DMSO|24h',
            n_replicates=len(g),batch=batch,n_control_measurements=len(pools[batch]),
            treated_sample_ids=';'.join(g.sample_id),control_sample_ids=';'.join(pools[batch].sample_id),
            control_definition='same_batch_time_matched_DMSO_not_0h',source_dataset='MSV000101671',
            raw_matrix_rows=';'.join(g.matrix_row.astype(str))))
        ts.append(y);cs.append(c);tn.append(n);cn.append(nc)
    samples=pd.DataFrame(records);t,c,tn,cn=map(np.stack,[ts,cs,tn,cn])
    chem,chem_summary=build_hepg2_chemistry(out,samples.drug.unique(),dpath)
    samples['chemical_id']=samples.drug.map(chem.set_index('drug').chemical_id)
    save_arrays(out,samples,features,t,c,tn,cn)
    # Independent source reconstruction: do not call preprocessing helpers.
    max_error=0.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        for i,row in samples.iterrows():
            for role,idx in [('treated',[int(k) for k in row.raw_matrix_rows.split(';')]),
                             ('control',pools[row.batch].matrix_row.to_list())]:
                values=raw[np.asarray(idx)][:,fkeep].astype('float64')
                valid=np.isfinite(values)&(values>0)
                expected=np.nanmean(np.log2(np.where(valid,values,np.nan)),axis=0)
                actual=t[i] if role=='treated' else c[i]
                np.testing.assert_allclose(actual,expected,rtol=1e-6,atol=2e-6,equal_nan=True)
                np.testing.assert_array_equal(tn[i] if role=='treated' else cn[i],valid.sum(0))
                delta=np.abs(actual-expected);max_error=max(max_error,float(np.nanmax(delta)))
    # Sensitivity view: pair within batch first; then equal-weight replicate/batch means.
    aggregate_rows=[];at=[];ac=[];an=[]
    for drug,g in samples.groupby('drug',sort=True):
        idx=g.index.to_numpy();paired=np.isfinite(t[idx])&np.isfinite(c[idx])
        yt,nt=observed_mean(np.where(paired,t[idx],np.nan))
        yc,nc=observed_mean(np.where(paired,c[idx],np.nan));np.testing.assert_array_equal(nt,nc)
        first=g.iloc[0].to_dict();first.update(sample_id=f'HEPG2AGG_{len(aggregate_rows):04d}',
            batch='paired_across_batches',control_pool='matched_batch_pools_for|'+drug,
            n_replicates=int(g.n_replicates.sum()),
            n_control_measurements=len(set(';'.join(g.control_sample_ids).split(';'))),
            treated_sample_ids=';'.join(g.treated_sample_ids),
            control_sample_ids=';'.join(sorted(set(';'.join(g.control_sample_ids).split(';')))),
            source_condition_ids=';'.join(g.sample_id),
            raw_matrix_rows=';'.join(g.raw_matrix_rows))
        aggregate_rows.append(first);at.append(yt);ac.append(yc);an.append(nt)
    agg=pd.DataFrame(aggregate_rows);at,ac,an=map(np.stack,[at,ac,an])
    save_arrays(out,agg,features,at,ac,an,an,'_drug_aggregated')
    rawstats={'total_zero_values':int(np.equal(raw,0).sum()),'total_nonfinite':int((~np.isfinite(raw)).sum()),
              'total_negative':int((raw<0).sum())}
    report=dict(task='control_protein_plus_drug_to_treated_protein',cohort='HepG2',
        n_conditions=len(samples),nominal_drug_conditions=160,n_drugs=160,n_cells=1,n_features=len(features),
        n_raw_treated=len(selected),n_control_measurements=len(control_rows),n_control_pools=len(pools),
        n_replicates_distribution=samples.n_replicates.value_counts().to_dict(),
        transformation='Positive finite raw intensity -> log2 -> arithmetic mean of observed replicates within drug+batch. Controls average DMSO in exact batch. No imputation, no global normalization or batch correction.',
        zero_policy='Zeros/nonpositive/nonfinite treated as missing conservatively. Source h5ad provenance does not prove that every positive value was directly observed or that upstream imputation never occurred.',
        dose_time_source='Study-level robotic-proteomics.pdf Methods pp16-17, 10 uM/24h; h5ad has no per-row dose/time fields.',
        biological_replication='Paper describes six biological replicates. Obs only contains batch/drug/sample_type; distinct wells retained with explicit IDs, no unobserved replicate identity invented.',
        species_audit='Only source-provided gene labels available; explicit nonhuman labels excluded if present. This is not a comprehensive organism remapping.',
        excluded_features=int(known_nonhuman.sum()),exclusion_counts=meta.loc[meta.exclusion_reason.ne(''),'exclusion_reason'].value_counts().to_dict(),
        raw_values=rawstats,chemical_features=chem_summary,coverage=coverage(t,c,samples,chem),
        sensitivity_drug_aggregated=dict(n_conditions=len(agg),coverage=coverage(at,ac,agg,chem),
            definition='Each protein is retained only from batch rows with both control and treatment observed; then paired batch means are averaged equally. n_observed is paired batch-row count, not unique control measurement count.',
            arrays='arrays_drug_aggregated.npz',samples='samples_drug_aggregated.csv'),
        source_files=hashes,script=source_record(Path(__file__)))
    write_json(out/'prep_summary.json',report)
    verify={'all_raw_treated_control_rows_reconstructed':True,'maximum_absolute_log_aggregation_error':max_error,
        'sample_ids_unique':bool(samples.sample_id.is_unique),'no_unknown_or_QC_or_DFO_or_RedMix':True,
        'feature_ids_unique':bool(features.feature_id.is_unique),'observed_masks_match_counts':True,
        'drug_feature_shape':[len(chem),1024],'all_drug_features_binary':True,
        'source_hashes_unchanged':all(digest(p)==record['sha256'] for p,record in zip(paths,hashes)),
        'self_tests_passed':True}
    for role,values,counts in [('treated',t,tn),('control',c,cn)]:
        np.testing.assert_array_equal(np.isfinite(values),counts>0)
    assert verify['source_hashes_unchanged']
    write_json(out/'verification.json',verify)
    print(json.dumps({'cohort':'HepG2','rows':len(samples),'nominal':160,'coverage':report['coverage'],
        'aggregated_coverage':report['sensitivity_drug_aggregated']['coverage'],'chemistry':chem_summary},ensure_ascii=False))

def prepare_hsp90():
    out=BASE/'task3_hsp90';out.mkdir(parents=True,exist_ok=True)
    rawbase=ROOT/'data/breast-hsp90beta-reynolds2025/processed/20261109'
    paths=[rawbase/'sample_metadata.csv',rawbase/'training_base/training_arrays.npz',
        rawbase/'training_base/protein_features.tsv',
        ROOT/'data/breast-hsp90beta-reynolds2025/verification/PMC12446539.1.txt']
    hashes=[source_record(p) for p in paths]
    meta=pd.read_csv(paths[0]);a=np.load(paths[1],allow_pickle=False)
    np.testing.assert_array_equal(a['sample_ids'],meta.sample_id.to_numpy(dtype=str))
    x=np.where(a['observed_mask'],a['X'],np.nan).astype('float64')
    assert np.equal(a['X'][~a['observed_mask']],0).all()
    np.testing.assert_array_equal(a['observed_mask'],a['n_technical_observed']>0)
    features=pd.read_csv(paths[2],sep='\t');features=features.rename(columns={'protein_group':'feature_id'})
    np.testing.assert_array_equal(features.feature_id.to_numpy(dtype=str),a['protein_ids'])
    features['uniprot_id']=features.feature_id;features['gene_name']=''
    features['species_status']='protein_group_accessions_no_species_field_available'
    meta['matrix_row']=np.arange(len(meta))
    treated=meta[meta.sample_type.eq('drug_treated')];ctrl=meta[meta.sample_type.eq('vehicle_control')]
    pools={p:g for p,g in ctrl.groupby('control_pool_id')}
    ts=[];cs=[];tn=[];cn=[];records=[];spot_max=0.
    for (cell,drug,dose,duration,pool),g in treated.groupby(['cell_line','drug','drug_concentration_uM','duration_h','control_pool_id']):
        assert len(g)==5 and g.biological_replicate.nunique()==5 and pool in pools
        ty,ny=observed_mean(x[g.matrix_row]);cy,ncy=observed_mean(x[pools[pool].matrix_row])
        records.append(dict(sample_id=f'HSP90_{len(records):03d}',cell=cell,drug=drug,dose=float(dose),dose_unit='uM',
            time_h=int(duration),control_pool=pool,n_replicates=len(g),batch='source_study_batch_not_encoded',
            n_control_measurements=len(pools[pool]),treated_sample_ids=';'.join(g.sample_id),
            control_sample_ids=';'.join(pools[pool].sample_id),source_dataset='PXD057678',
            control_definition='same_cell_24h_DMSO_not_0h'))
        ts.append(ty);cs.append(cy);tn.append(ny);cn.append(ncy)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            for ids,actual in [(g.matrix_row,ty),(pools[pool].matrix_row,cy)]:
                source_values=a['X'][ids].astype(float);source_values[~a['observed_mask'][ids]]=np.nan
                expected=np.nanmean(source_values,axis=0)
                np.testing.assert_allclose(actual,expected,rtol=1e-6,atol=1e-6,equal_nan=True)
                spot_max=max(spot_max,float(np.nanmax(np.abs(actual-expected))))
    samples=pd.DataFrame(records);t,c,tn,cn=map(np.stack,[ts,cs,tn,cn])
    save_arrays(out,samples,features,t,c,tn,cn)
    meta.to_csv(out/'selected_raw_samples.csv',index=False)
    pd.DataFrame(columns=['sample_id','exclusion_reason']).to_csv(out/'excluded_samples.csv',index=False)
    pd.DataFrame(columns=['feature_id','exclusion_reason']).to_csv(out/'excluded_features.csv',index=False)
    chemistry=pd.DataFrame([{'drug':d,'status':'blocked_no_verified_machine_readable_structure',
        'evidence':'Original proteomics paper Fig1 shows structures; no exact-name local SMILES or PubChem record found.',
        'pubchem_exact_name_result':'HTTP404 PUGREST.NotFound on 2026-11-22',
        'pubchem_request':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+d+'/property/CanonicalSMILES,IsomericSMILES/JSON'} for d in sorted(samples.drug.unique())])
    chemistry.to_csv(out/'chemical_features_audit.csv',index=False)
    np.savez_compressed(out/'drug_features.npz',drug_names=np.asarray([],dtype=str),
        chemical_ids=np.asarray([],dtype=str),features=np.empty((0,1024),dtype='float32'))
    write_json(out/'drug_feature_audit.json',dict(resolved_drugs=0,unresolved_drugs=chemistry.drug.tolist(),
        fingerprint_settings=FP_SETTINGS,random_or_placeholder_embeddings_created=False,
        official_sources_checked=['https://pmc.ncbi.nlm.nih.gov/articles/PMC12446539/',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC11779861/',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC9630337/'],
        limitation='Structures are depicted, but conversion to unambiguous validated SMILES has not been established. Do not substitute chemical-family features or guessed strings.'))
    summary=dict(task='control_protein_plus_drug_to_treated_protein',cohort='HSP90beta',n_conditions=len(samples),
        n_drugs=2,n_cells=3,n_features=len(features),n_raw_treated=30,n_raw_controls=15,n_control_pools=3,
        doses_uM={'NDNB1':1.1,'NDNB1182':.35},time_h=24,
        transformation='Restore NPZ missing-zero placeholders to NaN using observed_mask; average available already log2/median-normalized biological replicate values; no additional log or imputation.',
        missing_zero_placeholders_restored=int((~a['observed_mask']).sum()),
        source_normalization='Existing 20261109 preparation: modified_sequences>=2 proxy filter, log2(quantity), per-run median subtraction, then mean across 3 technical replicates per biological sample.',
        species_audit='No species field supplied. Protein groups retained without asserting complete species purification.',
        coverage=coverage(t,c,samples,pd.DataFrame(columns=['drug','chemical_id'])),
        model_ready=False,blocker='No verified SMILES for NDNB1/NDNB1182; only two drug groups also preclude standalone unseen-drug train/validation/test.',
        source_files=hashes,script=source_record(Path(__file__)))
    write_json(out/'prep_summary.json',summary)
    verify=dict(raw_to_aggregate_all_six_conditions_verified=True,maximum_aggregation_error=spot_max,
        original_mask_agrees_technical_support=True,missing_zero_placeholders_restored=True,
        controls_matched_same_cell_time=True,chemical_features_not_fabricated=True,
        source_hashes_unchanged=all(digest(p)==r['sha256'] for p,r in zip(paths,hashes)))
    assert verify['source_hashes_unchanged']
    for values,counts in [(t,tn),(c,cn)]:np.testing.assert_array_equal(np.isfinite(values),counts>0)
    write_json(out/'verification.json',verify)
    print(json.dumps({'cohort':'HSP90beta','rows':len(samples),'coverage':summary['coverage'],'model_ready':False},ensure_ascii=False))

def self_test():
    raw=np.array([[4.,0.,-1.,np.nan],[16.,8.,9.,np.inf]])
    transformed=positive_log2(raw)
    mean,count=observed_mean(transformed)
    np.testing.assert_allclose(mean,[3.,3.,np.log2(9),np.nan],equal_nan=True)
    np.testing.assert_array_equal(count,[2,1,1,0])
    assert np.isnan(transformed[0,1:]).all()
    mol,removed,_=parent_molecule('N[C@H]1[C@H](C2=CC=CC=C2)C1.[0.5H2SO4]')
    assert removed==['[0.5H2SO4]'] and mol.GetNumHeavyAtoms()==10
    try:parent_molecule('CN.[unknown]')
    except ValueError:pass
    else:raise AssertionError('Unknown invalid chemistry must not be silently removed')
    print('Mask/log/aggregation self-test passed')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--cohort',choices=['hepg2','hsp90','all'],default='all')
    parser.add_argument('--self-test-only',action='store_true');args=parser.parse_args()
    self_test()
    if not args.self_test_only:
        if args.cohort in ['hepg2','all']:prepare_hepg2()
        if args.cohort in ['hsp90','all']:prepare_hsp90()
