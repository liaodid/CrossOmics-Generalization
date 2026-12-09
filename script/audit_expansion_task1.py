"""Read-only metadata audit for Task1 expansion; writes only task1 audit outputs.

No matrix downloads, no fitting, and no changes to baseline or source data.
Chemical identities use local recorded SMILES, largest fragment and RDKit full
InChIKey, matching the existing baseline representation policy.
"""
from pathlib import Path
import csv, json, re, sys, zipfile, io, gzip
from collections import defaultdict
ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT/'tmp/rna24_deps'))
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
OUT=ROOT/'reports/data-expansion-audit-2026-11-22'
OUT.mkdir(parents=True,exist_ok=True)

def read(rel):
    return pd.read_csv(ROOT/rel,keep_default_na=False)
def flag(s):return s.astype(str).str.lower().eq('true')
def nk(s):return re.sub(r'\s+',' ',str(s).strip()).casefold()
def bk(s):return re.sub(r'[^a-z0-9+]','',str(s).lower())
def aliases(s):
    vals=[s.strip()]
    if '(' in s and not s.startswith('('):vals.append(s.split('(')[0].strip())
    for group in re.findall(r'\(([^()]*)\)',s):vals.extend(a.strip() for a in group.split(',') if len(a.strip())>2)
    return list(dict.fromkeys(bk(v) for v in vals if v))
cache={}
def chemical(s):
    if not s:return ''
    if s in cache:return cache[s]
    try:
        mol=Chem.MolFromSmiles(s)
        if mol is None:result=''
        else:
            mol=max(Chem.GetMolFrags(mol,asMols=True,sanitizeFrags=True),key=lambda m:m.GetNumHeavyAtoms())
            result=Chem.MolToInchiKey(mol)
    except Exception:result=''
    cache[s]=result
    return result

cm=read('results/unipert-g2cp_ptds/results/cmap_compound_structure_map.csv')
ta=read('reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv')
ni=pd.read_csv(ROOT/'results/unipert-g2cp_ptds/results/rna_obs_inventory.csv',usecols=['cmap_name','pert_id'],keep_default_na=False).drop_duplicates()
pidmap=defaultdict(list); namemap=defaultdict(list); tahoemap=defaultdict(list)
for r in cm.to_dict('records'):
    if r['canonical_smiles']:pidmap[r['pert_id']].append(r['canonical_smiles'])
for r in ni.merge(cm[['pert_id','canonical_smiles']],on='pert_id').to_dict('records'):
    if r['canonical_smiles']:namemap[bk(r['cmap_name'])].append((r['cmap_name'],r['canonical_smiles'],'LINCS_local_name_structure_join'))
for r in ta.to_dict('records'):
    if r['canonical_smiles']:
        t=(r['drug'],r['canonical_smiles'],'Tahoe_local_structure_map')
        namemap[bk(r['drug'])].append(t);tahoemap[nk(r['drug'])].append(t)

def resolve(name,pid='',tahoe=False):
    # A direct measured perturbation ID is stronger than a cross-source name.
    if pid in pidmap:
        vals={chemical(s) for s in pidmap[pid]}-{''}
        if len(vals)==1:return next(iter(vals)),'direct_pert_id'
        if len(vals)>1:return '','ambiguous_direct_pert_id'
    hits=[]
    if tahoe:hits=tahoemap.get(nk(name),[])
    if not hits:
        for a in aliases(str(name)):hits.extend(namemap.get(a,[]))
    vals={chemical(s) for n,s,src in hits}-{''}
    exact={chemical(s) for n,s,src in hits if bk(n)==bk(name)}-{''}
    if len(exact)==1:vals=exact
    if len(vals)==1:return next(iter(vals)),'local_name_or_declared_alias'
    return '',('ambiguous_local_name' if vals else 'unresolved')

base={};base_drugs={};base_cells={};base_chem={}
for key,cohort in [('primary','task1_sciplex3'),('sensitivity','task1')]:
    s=read(f'data/perturbation-baselines-2026-11-20/{cohort}/samples.csv')
    a=read(f'data/perturbation-baselines-2026-11-20/{cohort}/chemical_features_audit.csv')
    good=a[a.status.eq('resolved')]
    used=s[s.drug.isin(good.drug)]
    base[key]={'conditions_before_chemistry':len(s),'conditions_with_chemistry':len(used),'drug_labels_before_chemistry':s.drug.nunique(),'drug_labels_with_chemistry':good.drug.nunique(),'chemical_groups':good.chemical_id.nunique(),'cells':sorted(s.cell.unique())}
    base_drugs[key]={nk(x) for x in good.drug};base_cells[key]=set(s.cell);base_chem[key]=set(good.chemical_id)
base_drugs['combined']=base_drugs['primary']|base_drugs['sensitivity']
base_cells['combined']=base_cells['primary']|base_cells['sensitivity']
base_chem['combined']=base_chem['primary']|base_chem['sensitivity']

def standard(df,source,geo=False):
    d=df.copy()
    d['control']=flag(d.is_control)
    d['cell']=d['cell_key']
    d['drug']=d['drug_key'] if geo else d['rna_drug'].astype(str).str.strip()
    d['drug_norm']=d.drug.map(nk)
    d['time']=pd.to_numeric(d['time_h'],errors='coerce')
    d['dose']=pd.to_numeric(d['dose_value' if geo else 'dose_uM'],errors='coerce')
    d['unit']=d['dose_unit'] if 'dose_unit' in d else d.get('pert_dose_unit','')
    d['plate_key']=d.get('plate',pd.Series('',index=d.index))
    d['source']=source
    d['pid']=d.get('pert_id',pd.Series('',index=d.index))
    return d

sources={}
for name,prefix in [('LINCS-I','lincs1'),('LINCS-II','lincs2'),('Tahoe-C3A','tahoe'),('sciPlex3-MCF7','sciplex_results')]:
    sources[name]=standard(read(f'reports/drive-run-audit-20261113/{prefix}__samples.csv'),name)
for g in ['GSE186341','GSE99116']:
    sources[g+'-selected']=standard(read(f'reports/rna24h-proteome-alignment-2026-11-12/{g}/matched_rna_obs.csv'),g+'-selected',True)
    sources[g+'-full']=standard(read(f'reports/rna24h-proteome-alignment-2026-11-12/{g}/all_rna_columns_audit.csv'),g+'-full',True)

summaries=[];drug_audits=[];cell_audits=[]
for name,d in sources.items():
    d=d[d.time.eq(24)].copy();sources[name]=d
    tr=d[~d.control].copy();co=d[d.control].copy()
    if 'pert_type' in d:veh=co[co.pert_type.eq('ctl_vehicle')]
    elif 'control_type' in d:veh=co[co.control_type.isin(['DMSO','vehicle','control_vehicle_unspecified'])]
    else:veh=co
    pairs=set(zip(co.cell,co.time)); vpairs=set(zip(veh.cell,veh.time))
    pg=set(zip(veh.cell,veh.plate_key,veh.time))
    tr['same_cell_time_control']=[(r.cell,r.time) in pairs for r in tr.itertuples()]
    tr['same_cell_time_vehicle']=[(r.cell,r.time) in vpairs for r in tr.itertuples()]
    tr['same_plate_time_vehicle']=[bool(r.plate_key) and (r.cell,r.plate_key,r.time) in pg for r in tr.itertuples()]
    tr['qc30']=pd.to_numeric(tr['n_cells'],errors='coerce').ge(30) if 'n_cells' in tr else True
    if 'n_cells' in veh:
        qveh=veh[pd.to_numeric(veh.n_cells,errors='coerce').ge(30)]
        qpg=set(zip(qveh.cell,qveh.plate_key,qveh.time))
        tr['qc30_plate_vehicle']=[bool(r.plate_key) and (r.cell,r.plate_key,r.time) in qpg for r in tr.itertuples()]
    else:tr['qc30_plate_vehicle']=tr.same_plate_time_vehicle
    unique=tr[['drug','pid']].drop_duplicates()
    resolutions={}
    for r in unique.itertuples():
        chem,method=resolve(r.drug,r.pid,name=='Tahoe-C3A')
        resolutions[(r.drug,r.pid)]=(chem,method)
        drug_audits.append({'source':name,'drug':r.drug,'pert_id':r.pid,'chemical_id':chem,'method':method,
            'new_name_vs_primary':nk(r.drug) not in base_drugs['primary'],
            'new_chemical_vs_primary':bool(chem) and chem not in base_chem['primary'],
            'new_chemical_vs_combined':bool(chem) and chem not in base_chem['combined']})
    tr['chemical_id']=[resolutions[(r.drug,r.pid)][0] for r in tr.itertuples()]
    tr['chemical_method']=[resolutions[(r.drug,r.pid)][1] for r in tr.itertuples()]
    sources[name]=pd.concat([tr,co],ignore_index=True)
    mapped=tr[tr.chemical_id.ne('')]
    stage=mapped[mapped.qc30 & mapped.qc30_plate_vehicle]
    condcols=['cell','drug_norm','dose','unit','time']
    s={'source':name,'observations_24h':len(d),'treated_24h':len(tr),'controls_24h':len(co),'vehicle_controls_24h':len(veh),
       'cells':sorted(tr.cell.unique()),'n_cells':tr.cell.nunique(),'drug_labels':tr.drug_norm.nunique(),'pert_ids':tr.pid.replace('',pd.NA).nunique(),
       'cell_drug_pairs':tr[['cell','drug_norm']].drop_duplicates().shape[0],
       'cell_drug_dose_time_conditions':tr[condcols].drop_duplicates().shape[0],
       'plate_cell_drug_dose_time_conditions':tr[condcols+['plate_key']].drop_duplicates().shape[0],
       'same_cell_time_anycontrol_treated':int(tr.same_cell_time_control.sum()),
       'same_cell_time_vehicle_treated':int(tr.same_cell_time_vehicle.sum()),
       'same_plate_time_vehicle_treated':int(tr.same_plate_time_vehicle.sum()),
       'qc30_treated':int(tr.qc30.sum()),'qc30_controls':int(pd.to_numeric(co.n_cells).ge(30).sum()) if 'n_cells' in co else None,
       'qc30_treated_with_qc30_sameplate_vehicle':int((tr.qc30 & tr.qc30_plate_vehicle).sum()),
       'mapped_treated':len(mapped),'mapped_drug_labels':mapped.drug_norm.nunique(),'mapped_chemical_groups':mapped.chemical_id.nunique(),
       'mapped_samecelltime_control_treated':int(mapped.same_cell_time_control.sum()),
       'mapped_qc30_sameplate_vehicle_treated':len(stage),'mapped_qc30_sameplate_vehicle_drug_labels':stage.drug_norm.nunique(),
       'mapped_qc30_sameplate_vehicle_chemical_groups':stage.chemical_id.nunique(),
       'mapped_qc30_sameplate_vehicle_conditions':stage[condcols+['plate_key']].drop_duplicates().shape[0]}
    for b in ['primary','combined']:
        s['new_cells_vs_'+b]=sorted(set(tr.cell)-{bk(x).upper() for x in base_cells[b]})
        s['new_label_names_vs_'+b]=len(set(tr.drug_norm)-base_drugs[b])
        s['new_mapped_chemical_groups_vs_'+b]=len(set(mapped.chemical_id)-base_chem[b])
        s['new_eligible_chemical_groups_vs_'+b]=len(set(stage.chemical_id)-base_chem[b])
    if 'n_cells' in d:
        s['source_single_cells']=int(pd.to_numeric(d.n_cells).sum())
        s['treated_n_cells_min']=int(pd.to_numeric(tr.n_cells).min())
        s['controls_n_cells_min']=int(pd.to_numeric(co.n_cells).min())
    for cell,t in tr.groupby('cell'):
        cell_audits.append({'source':name,'cell':cell,'treated':len(t),'controls':len(co[co.cell.eq(cell)]),'drugs':t.drug_norm.nunique(),'mapped_treated':int(t.chemical_id.ne('').sum()),'mapped_qc30_sameplate_vehicle':int((t.chemical_id.ne('')&t.qc30&t.qc30_plate_vehicle).sum())})
    summaries.append(s)
    tr.to_csv(OUT/f'task1_{name.lower().replace("-","_")}_treated_audit.csv',index=False)

a=sources['LINCS-I'];b=sources['LINCS-II'];at=a[~a.control];bt=b[~b.control]
cross={}
for col in ['inst_id','pid','drug_norm','chemical_id']:
    sa=set(at[col])-{'','DMSO'};sb=set(bt[col])-{'','DMSO'}
    cross[col]={'phaseI':len(sa),'phaseII':len(sb),'intersection':len(sa&sb),'union':len(sa|sb),'only_phaseI':len(sa-sb),'only_phaseII':len(sb-sa)}
cross['all_observation_inst_id_intersection']=len(set(a.inst_id)&set(b.inst_id))
cross['chemical_identity_missing_is_not_counted_as_one_identity']=True
for cols in [['cell','pid','dose','time'],['cell','drug_norm','dose','time']]:
    sa=set(map(tuple,at[cols].to_numpy()));sb=set(map(tuple,bt[cols].to_numpy()))
    cross['_'.join(cols)]={'phaseI':len(sa),'phaseII':len(sb),'intersection':len(sa&sb),'union':len(sa|sb)}
both=pd.concat([at,bt],ignore_index=True)
eligible=both[both.chemical_id.ne('') & both.qc30 & both.qc30_plate_vehicle]
cross['combined_treated_observations']=len(both)
cross['combined_controls']=int(a.control.sum()+b.control.sum())
cross['combined_mapped_sameplate_vehicle_treated']=len(eligible)
cross['combined_mapped_sameplate_vehicle_drug_names']=eligible.drug_norm.nunique()
cross['combined_mapped_sameplate_vehicle_chemical_groups']=eligible.chemical_id.nunique()
cross['combined_new_mapped_sameplate_vehicle_chemical_groups_vs_primary']=len(set(eligible.chemical_id)-base_chem['primary'])
cross['combined_new_mapped_sameplate_vehicle_chemical_groups_vs_combinedbaseline']=len(set(eligible.chemical_id)-base_chem['combined'])
for cols in [['cell','chemical_id','dose','time'],['cell','chemical_id','dose','time','plate_key']]:
    groups={}
    sets=[]
    for label,d in [('phaseI',at),('phaseII',bt)]:
        mapped=d[d.chemical_id.ne('')]
        vals=set(map(tuple,mapped[cols].to_numpy()));sets.append(vals);groups[label]=len(vals)
    groups.update(intersection=len(sets[0]&sets[1]),union=len(sets[0]|sets[1]))
    cross['mapped_'+'_'.join(cols)]=groups
for cols in [['cell','pid','dose','time','plate_key']]:
    sa=set(map(tuple,at[cols].to_numpy()));sb=set(map(tuple,bt[cols].to_numpy()))
    cross['_'.join(cols)]={'phaseI':len(sa),'phaseII':len(sb),'intersection':len(sa&sb),'union':len(sa|sb)}

# Archived HepG2 source exists locally despite an older README saying Drive-only.
archive=ROOT.parent/'杭医所项目/google colab/virtualcell_hepg2_alignment_v1-20261015T133656Z-1-001.zip'
prefix='virtualcell_hepg2_alignment_v1/'
with zipfile.ZipFile(archive) as z:
    md=pd.read_csv(io.BytesIO(z.read(prefix+'results/GSE51952_sample_metadata_original.csv')),keep_default_na=False)
    parsed=md.title.str.extract(r'^HepG2_(?P<dose>[^_]+)_(?P<unit>[^_]+)_(?P<drug>.+)_24h_rep(?P<replicate>\d+)$')
    assert parsed.notna().all().all() and md.characteristics_ch1_4.eq('treatment time: 24h').all()
    parsed['sample_id']=md.sample_id
    parsed['control']=parsed.drug.str.match(r'^(DMSO|PBS)_\d+$')
    parsed['negative_compound_control']=parsed.drug.eq('D-mannitol')
    parsed['chemical_id']=[resolve(n)[0] if not c else '' for n,c in zip(parsed.drug,parsed.control)]
    parsed['compound_match_method']=[resolve(n)[1] if not c else 'vehicle' for n,c in zip(parsed.drug,parsed.control)]
    parsed.to_csv(OUT/'task1_gse51952_archived_metadata.csv',index=False)
    gm=parsed[~parsed.control]
    pharma=gm[~gm.negative_compound_control]
    header=gzip.decompress(z.read(prefix+'raw/GSE51952_series_matrix.txt.gz')).decode('utf-8')
    table=header.split('!series_matrix_table_begin')[1].split('!series_matrix_table_end')[0].strip().splitlines()
    assert len(table[0].split('\t'))==106 and len(table)-1==18988
    reviews=json.loads(z.read(prefix+'review/controls_review_v2.json').decode('utf-8'))
    archived={'archive':str(archive),'matrix_member':prefix+'raw/GSE51952_series_matrix.txt.gz','matrix_shape_genes_by_samples':[18988,105],
      'observations_24h':len(parsed),'nonvehicle_compound_treated':len(gm),'vehicle_controls':int(parsed.control.sum()),
      'vehicle_control_groups':parsed[parsed.control].drug.nunique(),'dmso_controls':int(parsed.drug.str.startswith('DMSO_').sum()),'pbs_controls':int(parsed.drug.str.startswith('PBS_').sum()),
      'nonvehicle_compound_labels':gm.drug.nunique(),'nonvehicle_compound_dose_conditions':len(gm[['drug','dose','unit']].drop_duplicates()),
      'd_mannitol_negative_compound_control_observations':int(gm.negative_compound_control.sum()),
      'pharmaceutical_treated_excluding_d_mannitol':len(pharma),'pharmaceutical_labels_excluding_d_mannitol':pharma.drug.nunique(),
      'mapped_nonvehicle_observations':int(gm.chemical_id.ne('').sum()),'mapped_nonvehicle_chemical_groups':gm.loc[gm.chemical_id.ne(''),'chemical_id'].nunique(),
      'verified_control_pair_assignments':len(reviews['pairs']),
      'processing_statement':md.data_processing.unique().tolist(),
      'status':'Local archive verified; batch-to-treatment control mapping unresolved; RMA-normalized microarray separate cohort; no new prepared training arrays.'}

c3=sources['Tahoe-C3A'];c3=c3[(~c3.control)&c3.chemical_id.ne('')&c3.qc30&c3.qc30_plate_vehicle]
c3chem=set(c3.chemical_id)
unions={'baseline_primary_chemical_groups':len(base_chem['primary']),
 'baseline_sensitivity_chemical_groups':len(base_chem['sensitivity']),
 'baseline_primary_sensitivity_intersection':len(base_chem['primary']&base_chem['sensitivity']),
 'baseline_combined_chemical_groups':len(base_chem['combined']),
 'baseline_plus_c3a_chemical_groups':len(base_chem['combined']|c3chem),
 'new_c3a_chemical_groups_vs_baselines':len(c3chem-base_chem['combined']),
 'core_three_cohorts_aggregated_conditions':1011+87+len(c3[['cell','drug_norm','dose','unit','time','plate_key']].drop_duplicates()),
 'core_cohort_warning':'C3A metadata eligibility and grouping only; matrix remains Drive-documented; cohort not newly prepared. Do not call this locally ready.'}
all_cells=set().union(*(set(d.cell) for n,d in sources.items() if not n.endswith('-selected')))
unions['all_source_cell_backgrounds']=sorted(all_cells)
unions['all_source_cell_background_count']=len(all_cells)
unions['raw_inventory_observations_including_archived_gse51952_and_historical_hs578t']=sum(len(d) for n,d in sources.items() if not n.endswith('-selected'))+105+119
unions['raw_inventory_treated_including_d_mannitol']=sum(int((~d.control).sum()) for n,d in sources.items() if not n.endswith('-selected'))+len(gm)+91
unions['raw_inventory_controls_excluding_d_mannitol']=sum(int(d.control.sum()) for n,d in sources.items() if not n.endswith('-selected'))+33+28

result={'audit_date':'2026-11-22','baseline':base,'sources':summaries,'lincs_crossphase':cross,'gse51952_archived':archived,'cross_source_unions':unions,
 'method':['Counts are rows in existing metadata, not newly verified expression matrices.','Dose/plate condition counts are metadata grouping possibilities; no expression aggregation was performed.','Local structure mapping uses direct LINCS pert_id first; fallback uses the existing baseline normalized-name and explicitly declared alias policy. Unresolved or ambiguous structures excluded.','Same cell+plate+24h vehicle is metadata eligibility, not a validated experimental pairing. LINCS-II uses detection plate; GEO batch pairing unresolved.','n_cells>=30 applies to treated and same-plate control wells in single-cell sources. No additional single-cell QC applied.','Tahoe-C3A and LINCS matrices documented on Drive only; locally inspected metadata and completed manifests.','GEO full and selected rows overlap; never sum them. LINCS Level3, RNA counts, and log2(RPKM+1) are separate cohorts.']}
(OUT/'task1_summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
pd.DataFrame(summaries).to_csv(OUT/'task1_source_summary.csv',index=False)
pd.DataFrame(drug_audits).to_csv(OUT/'task1_drug_structure_audit.csv',index=False)
pd.DataFrame(cell_audits).to_csv(OUT/'task1_cell_summary.csv',index=False)
print(json.dumps(result,ensure_ascii=False,indent=2))
