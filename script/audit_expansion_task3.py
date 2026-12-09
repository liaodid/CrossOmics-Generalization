"""Read-only local Task 3 expansion audit. Writes only task3* audit artifacts."""
from pathlib import Path
import sys, json, hashlib, re
from collections import Counter
ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT/'tmp/rna24_deps'))
import pandas as pd
import numpy as np
import h5py
from openpyxl import load_workbook

OUT = ROOT/'reports/data-expansion-audit-2026-11-22'
OUT.mkdir(parents=True, exist_ok=True)
sources = []
def source(relative):
    p = ROOT/relative
    sources.append({'path':relative, 'bytes':p.stat().st_size,
                    'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
    return p
def readcsv(relative, **kwargs):
    return pd.read_csv(source(relative), **kwargs)
def readjson(relative):
    return json.loads(source(relative).read_text(encoding='utf-8'))
def writejson(name,obj):
    (OUT/('task3_'+name+'.json')).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def norm(x):
    return re.sub(r'\s+',' ',str(x).strip().lower())

# Narrow explicit parent-name/alias mapping, used for diversity counts only.
# Does not establish complete stereochemical equivalence or merge sample conditions.
alias_sets = [
 ['Abemaciclib','Abemaciclib (methanesulfonate)'],
 ['Neratinib Maleate','Neratinib'],
 ['Lapatinib Ditosylate Hydrate','Lapatinib (ditosylate)','Lapatinib'],
 ['Erlotinib Hydrochloride','Erlotinib (Hydrochloride)'],
 ['Epirubicin Hydrochloride','Epirubicin HCl'],
 ['5-Fluorouracil','Fluorouracil (5-Fluoracil, 5-FU)'],
 ['Raloxifene Hydrochloride','Raloxifene HCl'],
 ['Everolimus','Everolimus (RAD001)'],
 ['Doxorubicin Hydrochloride','Doxorubicin (Adriamycin) HCl'],
 ['Rocuronium (Bromide)','Rocuronium Bromide'],
 ['Vecuronium (bromide)','Vecuronium Bromide'],
]
ALIASES = {norm(v):norm(group[0]) for group in alias_sets for v in group}
def drugkey(x): return ALIASES.get(norm(x), norm(x))
def keys(values): return set(map(drugkey,values))

for evidence in [
    'pdf/robotic-proteomics.pdf','pdf/degrader-proteomics.pdf',
    'data/breast-hsp90beta-reynolds2025/verification/PMC12446539.1.txt',
    'data/hepg2-degrader-proteome-basu2026/verification/fda_01_globalvarianceanalysis.py',
    'data/hepg2-degrader-proteome-basu2026/verification/fda_02_limma_drug.R',
]: source(evidence)

base='data/perturbation-baselines-2026-11-20/task3/'
ptds=readcsv(base+'samples.csv')
pdrugs=readcsv(base+'drugs.csv')
prep=readjson(base+'prep_summary.json')
baseline=dict(conditions=len(ptds),raw_treated=int(ptds.n_replicates.sum()),
    control_measurements=len(set(';'.join(ptds.control_sample_ids).split(';'))),
    control_pools=ptds.control_pool.nunique(),drug_labels=pdrugs.drug.nunique(),
    fingerprint_groups=pdrugs.chemical_id.nunique(),cell_labels=sorted(ptds.cell.unique()),
    feature_rows=prep['n_features'],
    cell_drug_pairs=ptds[['cell','drug_id']].drop_duplicates().shape[0],
    conditions_without_instrument=ptds[['cell','drug_id','dose','time_h']].drop_duplicates().shape[0],
    dose_values=sorted(ptds.dose.unique().tolist()),
    conditions_definition='cell + drug ID + source numeric dose + 24 h + instrument + arm/control pool')
assert baseline['conditions']==1380 and baseline['raw_treated']==3131

with h5py.File(source('data/hepg2/raw.h5ad'),'r') as f:
    def hcol(k):
        v=f['obs'][k]
        return v['categories'].asstr()[:][v['codes'][:]] if isinstance(v,h5py.Group) else v.asstr()[:]
    hep=pd.DataFrame({k:hcol(k) for k in f['obs'].keys()})
    hx=f['X'][:]
    hep_numeric=dict(shape=list(hx.shape),zero_values=int(np.equal(hx,0).sum()),
        zero_fraction=float(np.equal(hx,0).mean()),nonfinite=int((~np.isfinite(hx)).sum()),
        minimum=float(hx.min()),maximum=float(hx.max()),
        layer_names=list(f['layers'].keys()),uns_keys=list(f['uns'].keys()))
    del hx
hep_named=hep[hep.sample_type.eq('Drug') & hep.drug.ne('Drug')].copy()
hep_controls=hep[hep.sample_type.eq('Control')]
control_batches=set(hep_controls.batch)
hep_named['has_same_batch_control']=hep_named.batch.isin(control_batches)
hep_eligible=hep_named[hep_named.has_same_batch_control]
details=pd.read_excel(source('data/hepg2/drug_details.xlsx'))
details['name_key']=details.ProductName.map(norm)
assert not details.name_key.duplicated().any()
hep_drugs=hep_named.groupby('drug').agg(measurements=('_index','size'),
    batch_count=('batch','nunique'),all_same_batch_control=('has_same_batch_control','all')).reset_index()
hep_drugs=hep_drugs.merge(details[['name_key','CAS Number','Smiles','Synonyms']],
    left_on=hep_drugs.drug.map(norm),right_on='name_key',how='left')
hep_drugs.to_csv(OUT/'task3_hepg2_drugs.csv',index=False)
pd.crosstab(hep.batch,hep.sample_type).to_csv(OUT/'task3_hepg2_batch_controls.csv')
hep_summary=dict(**hep_numeric,sample_type_counts=hep.sample_type.value_counts().to_dict(),
    named_treated_measurements=len(hep_named),drug_labels=hep_named.drug.nunique(),
    replicate_count_distribution=hep_named.groupby('drug').size().value_counts().to_dict(),
    unknown_drug_rows=hep.loc[hep.sample_type.eq('Drug')&hep.drug.eq('Drug'),'_index'].tolist(),
    control_measurements=len(hep_controls),control_pools=len(control_batches),
    strictly_same_batch_control_conditions=hep_eligible.drug.nunique(),
    strictly_same_batch_control_measurements=len(hep_eligible),
    no_same_batch_control_drugs=sorted(hep_named.loc[~hep_named.has_same_batch_control,'drug'].unique()),
    details_exact_name_coverage=int(hep_drugs.Smiles.notna().sum()),
    missing_structure_labels=hep_drugs.loc[hep_drugs.Smiles.isna(),'drug'].tolist(),
    cell='HepG2',time_h=24,dose_uM=10,
    timing_dose_provenance='study-level local robotic-proteomics.pdf Methods pp16-17, not obs columns',
    missingness='No explicit observed mask/layers in h5ad; 10.6% entries are zero. Preserve zero-as-missing/intensity validity audit before normalization; finite does not imply observed.',
    replicate_provenance='study states six biological replicates; obs contains batch/drug/sample_type but no independent biological replicate identifier')

fda='data/hepg2-degrader-proteome-basu2026/'
basu=readcsv(fda+'raw/fda/SB_FDA_metadata_250304a.tsv')
bm=readcsv(fda+'raw/fda/SB_FDA_prmatrix_filtered_50_imputed_50_ltrfm_batched_summarized_250304.tsv',index_col=0)
verified=readjson(fda+'verification/fda_validation_summary.json')
assert list(bm.index)==basu.iloc[:,0].tolist()
basu_t=basu[basu.Drug.notna()];basu_c=basu[basu.Drug.isna()]
basu_summary=dict(matrix_shape=list(bm.shape),drug_labels=basu_t.Drug.nunique(),
    conditions=basu_t.Drug.nunique(),treated_rows=len(basu_t),control_rows=len(basu_c),
    all_numeric_finite=bool(np.isfinite(bm.values).all()),
    control_pools_ms_batch=basu_c['MS.Batch'].value_counts().to_dict(),
    treated_with_same_ms_batch_control=int(basu_t['MS.Batch'].isin(basu_c['MS.Batch']).sum()),
    cell='HepG2 C3a',time_h=24,dose_uM=10,
    timing_dose_provenance='study-level degrader-proteomics.pdf Methods p13; not sample-table columns',
    missingness='Author filtered/imputed/transformed/batch-corrected summarized matrix. No original observation mask local. Exclude from strictly observed-label primary scoring until recovered, or separate processed-label cohort.',
    biological_replicates='One released row per drug; no claim of three replicates. Source precursor aggregation is not proof of repeated independent samples.')

hb='data/breast-hsp90beta-reynolds2025/processed/20261109/'
hsp=readcsv(hb+'sample_metadata.csv')
hsp_t=hsp[hsp.sample_type.eq('drug_treated')];hsp_c=hsp[hsp.sample_type.eq('vehicle_control')]
hsp_conds=hsp_t.groupby(['cell_line','drug','drug_concentration_uM','duration_h']).size().reset_index(name='biological_replicates')
hsp_conds.to_csv(OUT/'task3_hsp90_conditions.csv',index=False)
ha=np.load(source(hb+'training_base/training_arrays.npz'),allow_pickle=False)
assert np.array_equal(ha['observed_mask'],ha['n_technical_observed']>0)
assert np.isfinite(ha['X'][ha['observed_mask']]).all()
assert np.equal(ha['X'][~ha['observed_mask']],0).all()
assert ha['X'].shape==(len(hsp),8781)
assert list(ha['sample_ids'])==hsp.sample_id.tolist()
hsp_summary=dict(biological_samples=len(hsp),treated_biological_samples=len(hsp_t),
    control_biological_samples=len(hsp_c),conditions=len(hsp_conds),drug_labels=hsp_t.drug.nunique(),
    cells=sorted(hsp.cell_line.unique()),technical_runs=int(hsp.n_technical_runs.sum()),
    treated_technical_runs=int(hsp_t.n_technical_runs.sum()),control_pools=hsp_c.control_pool_id.nunique(),
    feature_rows=len(readcsv(hb+'training_base/protein_features.tsv',sep='\t')),
    array_keys=ha.files,time_h=24,
    observed_mask_matches_positive_support=True,
    masked_zero_placeholder_values=int((~ha['observed_mask']).sum()),
    structure_status='NDNB1/NDNB1182 names and depicted structures in source paper; no model-ready SMILES/features established by sample metadata.',
    missingness='Explicit observed mask matches technical support. NPZ X stores zero at 111519 missing positions: loss/evaluation must use mask, never treat finite zero as observed. TSV retains missingness. Local modified-sequence filter is proxy for paper precursor filter.')

sun=readcsv('outputs/weekly_report/worklog_assets/sun_mmc3_column_inventory_20261109.csv')
wb=load_workbook(source('data/mmc3/mmc3.xlsx'),read_only=True,data_only=True)
ws=wb['A_protein_matrix']
sun_header=next(ws.iter_rows(values_only=True))
assert set(sun.column).issubset(set(sun_header))
sun_shape=[ws.max_row,ws.max_column];wb.close()
s24=sun[sun.time.eq(24)];s0=sun[sun.time.eq(0)]
sun_summary=dict(workbook_shape_including_header=sun_shape,measurement_columns=len(sun),
    time_counts=sun.time.value_counts().sort_index().to_dict(),
    treated_24h_measurements=len(s24),treated_24h_canonical_replicates=len(s24[['cell','drug','time','rep']].drop_duplicates()),
    conditions_24h=len(s24[['cell','drug','time']].drop_duplicates()),
    t0_measurements=len(s0),t0_canonical_replicates=len(s0[['cell','drug','time','rep']].drop_duplicates()),
    drug_labels=['Everolimus','Lapatinib','MK-2206'],cells=sorted(sun.cell.unique()),
    new_cells_vs_PTDS=['SKBR3','ZR75','MX1'],
    dose_status='Not encoded in source column names; do not infer 10 uM from another study.',
    control_status='Only t0 CTRL columns; separate true-baseline protocol, no matched 24h vehicle cohort.',
    repeat_status='Suffixes _rep/_extra/_add are repeated measurements; do not count as extra independent conditions.')

drug_sets={'PTDS':keys(pdrugs.drug),'HepG2_all':keys(hep_named.drug),
    'HepG2_same_batch_control':keys(hep_eligible.drug),'Basu_FDA':keys(basu_t.Drug),
    'HSP90beta':keys(hsp_t.drug),'Sun_24h':keys(sun_summary['drug_labels'])}
seen=drug_sets['PTDS'].copy();drug_rows=[];sequential=[]
for cohort in ['PTDS','HepG2_all','Basu_FDA','HSP90beta','Sun_24h']:
    ks=drug_sets[cohort]
    if cohort!='PTDS':sequential.append(dict(source=cohort,drug_label_groups=len(ks),
        new_vs_PTDS=len(ks-drug_sets['PTDS']),new_after_previous_sources=len(ks-seen),
        shared_with_PTDS=sorted(ks&drug_sets['PTDS'])))
    for k in sorted(ks):drug_rows.append(dict(source=cohort,normalized_drug_group=k,
        present_in_PTDS=k in drug_sets['PTDS']))
    seen|=ks
pd.DataFrame(drug_rows).to_csv(OUT/'task3_drug_groups.csv',index=False)
strict_union=set().union(*(drug_sets[k] for k in ['PTDS','HepG2_same_batch_control','Basu_FDA','HSP90beta']))
primary_union=set().union(*(drug_sets[k] for k in ['PTDS','HepG2_same_batch_control','HSP90beta']))
all_main_union=set().union(*(drug_sets[k] for k in ['PTDS','HepG2_all','Basu_FDA','HSP90beta']))
diversity=dict(explicit_alias_groups=alias_sets,sequential=sequential,
    primary_candidate_excluding_Basu_union_drug_name_groups=len(primary_union),
    same_batch_main_union_drug_name_groups=len(strict_union),all_main_union_drug_name_groups=len(all_main_union),
    including_Sun_union_drug_name_groups=len(seen),
    hepg2_basu_overlap=sorted(drug_sets['HepG2_all']&drug_sets['Basu_FDA']),
    main_cells_after_expansion=21,cells_after_Sun=24,
    warning='Name/parent-salt groups, not validated unique molecular structures. PTDS 62 identical-fingerprint groups are also not chemical identity. Lipoic acid vs racemic alpha-lipoic acid and Masoprocol vs unspecified NDGA retain distinct CAS/stereochemistry.')

# Cheap metadata-only PTDS extension counts; never reread 331 MB protein matrix.
pm=pd.read_excel(source('baseline/proteintalks/01_sample_info.xlsx'))
ids=readcsv('reports/initial-state-audit-2026-11-20/ptds_matrix_sample_ids.csv').iloc[:,0].astype(str)
pm=pm[pm.Sample_ID.astype(str).isin(set(ids))].copy()
def absent(s):return s.isna()|s.astype(str).str.strip().str.lower().isin(['','no','none','nan'])
pm['ctrl']=pm.Pert_Name1.eq('no') & absent(pm.Pert_Name2)
pm['pool']=pm[['Cell_Line','Pert_Time','Machine','Drug_Type']].astype(str).agg('|'.join,axis=1)
ctrl_pools=set(pm.loc[pm.ctrl,'pool'])
optional=[]
for time in [6,24,48]:
    for arm in ['single','combo']:
        q=pm[pm.Pert_Time.eq(time)&pm.Drug_Type.eq(arm)&~pm.ctrl]
        if arm=='single':q=q[~absent(q.Pert_Name1)&absent(q.Pert_Name2)]
        qmatch=q[q.pool.isin(ctrl_pools)]
        fields=['Cell_Line','Pert_ID1','Pert_Name1','Pert_Does1','Pert_Time','Machine','Drug_Type','pool']
        if arm=='combo':fields+=['Pert_ID2','Pert_Name2','Pert_Does2']
        optional.append(dict(time_h=time,arm=arm,raw_treated=len(q),
            raw_with_exact_control_pool=len(qmatch),conditions_with_exact_control_pool=len(qmatch.groupby(fields,dropna=False)),
            cells=qmatch.Cell_Line.nunique()))
pd.DataFrame(optional).to_csv(OUT/'task3_optional_PTDS_metadata_counts.csv',index=False)

summary=dict(date='2026-11-22',scope='Existing local MS protein only; no downloads/training/source changes.',
    baseline=baseline,HepG2=hep_summary,Basu_FDA=basu_summary,HSP90beta=hsp_summary,Sun_24h=sun_summary,
    diversity=diversity,optional_PTDS_metadata_only=optional,
    scenarios=[
      dict(name='PTDS + HSP90 biological-repeat aggregation',conditions=1386,new_conditions=6,percent_increase=6/1380*100,
           note='Smallest curated observation-mask extension; NDNB chemistry features still needed.'),
      dict(name='PTDS + HepG2 same-batch control + HSP90',conditions=1546,new_conditions=166,percent_increase=166/1380*100,
           nominal_conditions_without_PTDS_instrument_strata=1277,nominal_baseline=1111,
           normalized_name_groups=len(primary_union),culture_labels=20,
           source_treated_rows_plus_PTDS_replicates=3131+957+30,
           note='HepG2 intensity zero/observed mask and chemical-feature harmonization pending.'),
      dict(name='Add separately labelled Basu processed cohort',conditions=1624,new_conditions=244,percent_increase=244/1380*100,
           nominal_conditions_without_PTDS_instrument_strata=1355,nominal_baseline=1111,
           source_treated_rows_plus_PTDS_replicates=3131+957+78+30,
           note='78 Basu rows are already processed/imputed. Total is cohort-condition count, not count of independently observed protein targets.'),
      dict(name='After resolving HepG2 RedMix control provenance',conditions=1636,new_conditions=256,percent_increase=256/1380*100,
           nominal_conditions_without_PTDS_instrument_strata=1367,nominal_baseline=1111,
           source_treated_rows_plus_PTDS_replicates=3131+1029+78+30,
           note='Adds 12 RedMix conditions; currently no matching batch controls.'),
      dict(name='Plus separate Sun t0-baseline cohort',conditions=1663,new_conditions=283,percent_increase=283/1380*100,
           source_treated_rows_plus_PTDS_replicates=3131+1029+78+30+83,
           note='Includes 27 different-control-protocol conditions, 83 measured columns/81 canonical biological replicate IDs. Do not label all 1663 time-matched vehicle conditions.')],
    counting_rule='Conditions aggregate biological/technical repeated measurements at same study/cell/drug/dose/time, retaining PTDS instrument/control keys. Study-specific conditions are distinct supervision records but not automatically unique biological perturbations. Avoid replicate leakage across evaluation splits.')
summary['nominal_condition_audit']={
    'PTDS_without_machine_strata':1111,
    'primary_candidates_excluding_Basu_nominal_conditions':1277,
    'primary_candidates_excluding_Basu_model_rows':1546,
    'main_same_batch_nominal_conditions':1355,
    'main_same_batch_model_rows':1624,
    'main_after_RedMix_resolution_nominal_conditions':1367,
    'main_after_RedMix_resolution_model_rows':1636,
    'basis':'1111 PTDS nominal conditions +160/172 HepG2 +78 HepG2 C3a +6 HSP90. HepG2/C3a are absent in PTDS; HSP90 drugs are absent in PTDS and liver cohorts, so these new nominal conditions do not duplicate the baseline or each other.',
    'Sun_caveat':'27 Sun study conditions have t0 controls and unencoded dose; several cell/drug/time tuples overlap PTDS. Do not add 27 to a globally unique biological-condition total without resolving dose and protocol.'}
summary['recommended_tiers']={
    'priority_candidates':dict(sources=['PTDS','HepG2_same_batch_control','HSP90beta'],model_rows=1546,
        nominal_conditions=1277,normalized_name_groups=len(primary_union),culture_labels=20,
        status='Candidate expansion, not already unified/train-ready: establish HepG2 zero/missing semantics and replicate/control alignment; harmonize chemical features and protein IDs; preserve all observed masks.'),
    'separate_author_processed_Basu_cohort':dict(additional_rows=78,total_resource_rows=1624,
        total_nominal_conditions=1355,normalized_name_groups=len(strict_union),culture_labels=21,
        status='Basu original observed labels unavailable. Use as separate processed-label cohort; do not treat all published values as observed primary test labels.'),
    'broader_upper_bounds':dict(RedMix_pending_rows=12,Sun_different_protocol_rows=27,
        combined_resource_rows=1663,normalized_name_groups=300,culture_labels=24)}
cohort_rows=[
 dict(source='PTDS_24h_single',model_rows=1380,nominal_conditions=1111,treated_measurements=3131,control_measurements=284,drug_labels=63,culture_labels=18),
 dict(source='HepG2_same_batch_control',model_rows=160,nominal_conditions=160,treated_measurements=957,control_measurements=23,drug_labels=160,culture_labels=1),
 dict(source='HepG2_RedMix_pending',model_rows=12,nominal_conditions=12,treated_measurements=72,control_measurements=0,drug_labels=12,culture_labels=1),
 dict(source='Basu_FDA_processed_cohort',model_rows=78,nominal_conditions=78,treated_measurements=78,control_measurements=18,drug_labels=78,culture_labels=1),
 dict(source='HSP90beta',model_rows=6,nominal_conditions=6,treated_measurements=30,control_measurements=15,drug_labels=2,culture_labels=3),
 dict(source='Sun_separate_t0_protocol',model_rows=27,nominal_conditions=27,treated_measurements=83,control_measurements=32,drug_labels=3,culture_labels=9)]
pd.DataFrame(cohort_rows).to_csv(OUT/'task3_cohort_counts.csv',index=False)
writejson('summary',summary)
writejson('source_manifest',sources)
print(json.dumps({'baseline':baseline,'HepG2':hep_summary,'Basu':basu_summary,'HSP90':hsp_summary,'Sun':sun_summary,'diversity':diversity,'optional':optional},ensure_ascii=False,indent=2))
