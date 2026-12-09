"""Read-only source audit for task 2 (basal RNA -> basal protein), 2026-11-20.

Exports metadata candidates, not paired training matrices or biological equivalence.
Run with bundled Python; h5py is loaded from the existing local scientific deps.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT / 'tmp/rna24_deps'))
import h5py

OUT = ROOT / 'reports/initial-state-audit-2026-11-20'
OUT.mkdir(parents=True, exist_ok=True)
records, sources, numeric_checks = [], {}, []


def json_default(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f'Unsupported JSON value: {type(value).__name__}')


def source(path):
    p = Path(path)
    if not p.is_absolute():
        p = ROOT / p
    sources[str(p)] = {'bytes': p.stat().st_size, 'sha256': None}
    return p


def read(path, **kwargs):
    return pd.read_csv(source(path), **kwargs)


def canon(x):
    x = str(x).strip().upper().replace('-', '').replace(' ', '').replace('/', '')
    return {'M231': 'MDAMB231', 'M468': 'MDAMB468', 'ZR75': 'ZR751'}.get(x, x)


def add(modality, dataset, sample_id, cell, time_h, control_type, table,
        matrix_status, batch='', replicate='', note='', **extra):
    records.append(dict(modality=modality, dataset=dataset, sample_id=str(sample_id),
        cell_key=canon(cell), time_h=time_h, control_type=control_type,
        metadata_path=str(table), matrix_status=matrix_status,
        batch=str(batch), replicate=str(replicate), note=note, **extra))


def arr(obj):
    if isinstance(obj, h5py.Group):
        cat = arr(obj['categories']); codes = obj['codes'][:]
        return np.array([cat[i] if i >= 0 else None for i in codes], dtype=object)
    return obj.asstr()[:] if obj.dtype.kind in 'OSU' else obj[:]


def h5_obs(path):
    p = source(path)
    with h5py.File(p) as f:
        return pd.DataFrame({k: arr(v) for k, v in f['obs'].items()})


def h5_control_qc(path, row_indices, dataset):
    with h5py.File(path) as f:
        x = f['X']; rows = []
        if isinstance(x, h5py.Dataset):
            rows = [x[int(i), :] for i in row_indices]
        else:
            ptr = x['indptr'][:]
            rows = [x['data'][ptr[i]:ptr[i+1]] for i in row_indices]
        numeric_checks.append(dict(dataset=dataset, check='control_numeric_values',
            n_rows=len(rows), all_finite=all(np.isfinite(v).all() for v in rows),
            zero_rows=sum(np.count_nonzero(v) == 0 for v in rows)))


# Complete extraction metadata. Full LINCS and C3A matrices were not found locally.
for name, dataset in [('lincs1', 'LINCS_GSE92742'), ('lincs2', 'LINCS_GSE70138'),
                      ('sciplex_results', 'sciPlex3_MCF7'), ('tahoe', 'Tahoe_C3A')]:
    p = source(f'reports/drive-run-audit-20261113/{name}__samples.csv')
    d = pd.read_csv(p)
    for _, r in d[d.is_control].iterrows():
        typ = str(r.get('rna_drug', 'unspecified'))
        typ = {'UnTrt': 'untreated', 'DMSO_TF': 'DMSO', 'Vehicle': 'vehicle_unspecified'}.get(typ, typ)
        local = name == 'sciplex_results'
        add('RNA', dataset, r.rna_id, r.cell_key, 24, typ, p,
            'local_matrix' if local else 'completion_manifest_only_matrix_not_local',
            batch=r.plate, replicate=r.get('replicate', ''),
            note='No cross-study sample or biological replicate correspondence.',
            n_cells=r.get('n_cells', np.nan))

# All GEO controls, including controls not retained by previous drug alignment.
for dataset, folder in [('GSE99116', 'GSE99'), ('GSE186341', 'GSE18')]:
    p = source(f'reports/rna24h-proteome-alignment-2026-11-12/{dataset}/all_rna_columns_audit.csv')
    d = pd.read_csv(p); c = d[d.is_control]
    matrix = source(next((ROOT / 'data' / folder).glob('*.gz')))
    raw = pd.read_csv(matrix, index_col=0).to_numpy(dtype=float)
    hashes = []
    for _, r in c.iterrows():
        v = np.ascontiguousarray(raw[:, int(r.source_column_index)-1])
        digest = hashlib.sha256(v.tobytes()).hexdigest(); hashes.append(digest)
        add('RNA', dataset, r.rna_sample_id, r.cell_key, r.time_h, r.control_type,
            p, 'local_matrix', replicate=r.replicate_label,
            note=r.geo_mapping_status, profile_sha256=digest,
            finite_features=int(np.isfinite(v).sum()), n_features=len(v))
    numeric_checks.append(dict(dataset=dataset, check='control_full_vector_hashes',
        n_rows=len(c), unique_vectors=len(set(hashes)), all_finite=bool(np.isfinite(raw).all())))

# Local Tahoe HS578T is a separate dataset; never counted as a new cell background.
p = source('data/tahoe-100m/processed/ptds-alignment/pseudobulk_raw_counts.h5ad')
d = h5_obs(p); c = d[d.alignment_role.eq('plate_control')]
for _, r in c.iterrows():
    add('RNA', 'Tahoe_HS578T', r.pseudobulk_id, r.cell_name, r.time_h_from_paper,
        'DMSO', p, 'local_matrix', batch=r.plate, n_cells=r.n_cells,
        note='Old full-scan checkpoint not independently verified; available matrix inspected.')
h5_control_qc(p, c.index, 'Tahoe_HS578T')

# Legacy HepG2 archive contains an actual microarray matrix, not only alignment metadata.
p = source(ROOT.parent / '杭医所项目/google colab/virtualcell_hepg2_alignment_v1-20261015T133656Z-1-001.zip')
prefix = 'virtualcell_hepg2_alignment_v1/'
with zipfile.ZipFile(p) as z:
    md = pd.read_csv(io.BytesIO(z.read(prefix+'results/GSE51952_sample_metadata_original.csv')))
    text = gzip.decompress(z.read(prefix+'raw/GSE51952_series_matrix.txt.gz')).decode('utf-8')
    table = text.split('!series_matrix_table_begin')[1].split('!series_matrix_table_end')[0].strip()
    matrix = pd.read_csv(io.StringIO(table), sep='\t', index_col=0)
    c = md[md.title.str.contains('DMSO|PBS')]
    assert matrix.shape == (18988,105) and set(c.sample_id).issubset(matrix.columns)
    for _,r in c.iterrows():
        typ = 'DMSO' if 'DMSO' in r.title else 'PBS'
        match = re.search(r'(?:DMSO|PBS)_(\d+)_24h_rep(\d+)',r.title)
        v = np.ascontiguousarray(matrix[r.sample_id].to_numpy(float))
        add('RNA','GSE51952',r.sample_id,'HEPG2',24,typ,p,'local_matrix_in_zip',
            batch=match.group(1),replicate=match.group(2),
            note='0.5% vehicle; RMA-normalized microarray. Numbered control groups have no cross-study batch pairing.',
            profile_sha256=hashlib.sha256(v.tobytes()).hexdigest(),n_features=len(v))
    numeric_checks.append(dict(dataset='GSE51952',check='archived_control_matrix',n_rows=len(c),
        all_finite=bool(np.isfinite(matrix[c.sample_id].to_numpy(float)).all())))

# Older UniPert MCF7 control is a single author consensus; keep separate from basal abundance.
p = source('results/unipert-g2cp_ptds/results/matched_rna_with_controls.h5ad')
d = h5_obs(p); c = d[d.alignment_role.eq('author_control')]
with h5py.File(p) as f:
    v = f['X'][int(c.index[0]),:]
    legacy = dict(dataset='UniPert_MCF7_author_control',control_rows=len(c),
        n_features=len(v),minimum=float(v.min()),maximum=float(v.max()),
        treatment_type=str(c.iloc[0].pert_type),
        reason_not_added='Single consensus control with author-processed signature scale, not established basal RNA abundance; adds no cell background.')
(OUT/'legacy_control_exclusion.json').write_text(json.dumps(legacy,ensure_ascii=False,indent=2),encoding='utf-8')

p = source('data/sciplex3/processed/mcf7_24h_human/expression_human.h5ad')
d = h5_obs(p); h5_control_qc(p, d.index[d.is_control.astype(bool)], 'sciPlex3_MCF7')

# Additional pre-existing single-cell file outside the main repository.
p = source(ROOT.parent / '杭医所项目/dataset/c39.h5ad')
d = h5_obs(p); c = d[d.drug.astype(str).str.contains('DMSO|control|vehicle', case=False, regex=True)]
for keys, g in c.groupby(['cell_name', 'sample', 'plate', 'drug'], observed=True):
    cell, sample_id, plate, drug = keys
    add('RNA', 'Tahoe_c39_NCIH596', sample_id, cell, 24, 'DMSO', p, 'local_matrix',
        batch=plate, n_cells=len(g), note='Single-cell file; row here is sample-level control group. Time from Tahoe study protocol; no matching local protein background.')

# PTDS source metadata, checking both drug slots for absence of drug.
p = source('baseline/proteintalks/01_sample_info.xlsx')
d = pd.read_excel(p)
c = d[d.Pert_Name1.eq('no') & (d.Pert_Name2.isna() | d.Pert_Name2.eq('no'))]
for _, r in c.iterrows():
    add('protein', 'PTDS', r.Sample_ID, r.Cell_Line, r.Pert_Time, 'no_unspecified',
        p, 'local_matrix_header_pending', batch=r.Machine, replicate=r.BioRep,
        control_arm=r.Drug_Type,
        note='BioRep missing for controls; Machine is not biological batch; solvent unspecified in sample table.')

# Read only the xlsx header, streaming sharedStrings instead of materializing 10M strings.
matrix = source('baseline/proteintalks/02_protein_intensity_matrix.xlsx')
ns = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
with zipfile.ZipFile(matrix) as z:
    with z.open('xl/worksheets/sheet1.xml') as f:
        for _, e in ET.iterparse(f, events=['end']):
            if e.tag == ns+'row':
                cells = [(x.attrib, x.findtext(ns+'v')) for x in e]; break
    wanted = {int(v) for a, v in cells if a.get('t') == 's'}
    found = {}
    with z.open('xl/sharedStrings.xml') as f:
        it = ET.iterparse(f, events=['start','end']); _, root = next(it); idx=0
        for ev,e in it:
            if ev == 'end' and e.tag == ns+'si':
                if idx in wanted: found[idx] = ''.join(e.itertext())
                idx += 1; root.clear()
                if len(found) == len(wanted): break
    header = [found[int(v)] if a.get('t') == 's' else str(v) for a,v in cells]
ids = set(header[2:])
pd.DataFrame({'sample_id':header[2:]}).to_csv(OUT/'ptds_matrix_sample_ids.csv',index=False)
for r in records:
    if r['dataset'] == 'PTDS':
        r['matrix_status'] = 'local_header_verified_values_not_fully_audited' if r['sample_id'] in ids else 'missing_matrix_column'
numeric_checks.append(dict(dataset='PTDS', check='sample_header_join',
    metadata_control_rows=len(c), matrix_control_rows=sum(str(v) in ids for v in c.Sample_ID),
    raw_metadata_time0_rows=int((d.Pert_Time == 0).sum())))
print('PTDS metadata/header complete',flush=True)

# Sun controls are genuinely labeled t0; repeat injections do not add conditions.
p = source('outputs/weekly_report/worklog_assets/sun_mmc3_column_inventory_20261109.csv')
d = pd.read_csv(p); c = d[d.drug.eq('CTRL')]
source('data/mmc3/mmc3.xlsx')
for _,r in c.iterrows():
    add('protein', 'Sun_breast', r['column'], r.cell, r.time, 'CTRL_unspecified',
        p, 'local_matrix', replicate=r.rep,
        canonical_measurement_id=f'{r.cell}|{r.time}|{r.rep}',
        note='t0 label; suffixes rep/3ul/extra_add_rep can be repeat injections, not new biological states.')

p = source('data/hepg2/raw.h5ad'); d = h5_obs(p); c=d[d.sample_type.eq('Control')]
for _,r in c.iterrows():
    add('protein','HepG2_Mississippi',r['_index'],'HEPG2',24,'DMSO',p,'local_matrix',batch=r.batch,
        note='24h from study-level protocol; exclude QC and DFO positive-control perturbations.')
h5_control_qc(p,c.index,'HepG2_Mississippi')

p=source('data/hepg2-degrader-proteome-basu2026/verification/FDA_metadata_control_verified.csv')
d=pd.read_csv(p); c=d[d.sample_type_verified.str.contains('control',case=False)]
matrix=source('data/hepg2-degrader-proteome-basu2026/raw/fda/SB_FDA_prmatrix_filtered_50_imputed_50_ltrfm_batched_summarized_250304.tsv')
a=pd.read_csv(matrix,index_col=0)
assert set(c.sample_id).issubset(a.index)
for _,r in c.iterrows():
    add('protein','Basu_FDA',r.sample_id,'HEPG2C3A',24,'DMSO',p,'local_matrix',batch=r['MS.Batch'],
        note='Study-level cell/time identity; processed matrix already imputed/log-transformed/batch-corrected.')
numeric_checks.append(dict(dataset='Basu_FDA',check='control_values',n_rows=len(c),
    all_finite=bool(np.isfinite(a.loc[c.sample_id].to_numpy(float)).all())))

p=source('data/breast-hsp90beta-reynolds2025/processed/20261109/sample_metadata.csv')
d=pd.read_csv(p); c=d[d.sample_type.eq('vehicle_control') & d.included]
for _,r in c.iterrows():
    matrix=source(f'data/breast-hsp90beta-reynolds2025/processed/20261109/training_base/{r.cell_line}_samples_by_protein.tsv')
    add('protein','HSP90beta',r.sample_id,r.cell_line,r.duration_h,'DMSO',p,'local_matrix',
        replicate=r.biological_replicate,n_technical_runs=r.n_technical_runs,
        note='Technical runs already merged; five biological controls per cell line.')

# Author-model t0 rows: audit separately, never silently merge into measured controls.
p=source('data/proteintalks/PTV1_dataset_20261015/allcelltype_drugpair_crossdrug_loo_label.csv')
l=pd.read_csv(p,header=None); zero=set(l.index[l[1].eq(0)]); zrows=[]
p=source('data/proteintalks/PTV1_dataset_20261015/allcelltype_drugpair_crossdrug_expr.csv')
with p.open() as f:
    for i,row in enumerate(csv.reader(f)):
        if i in zero:
            v=np.array(row,dtype=float)
            zrows.append(dict(row_index=i,label=l.iloc[i,0],cell_key=canon(l.iloc[i,0].split('_')[0]),
                n_features=len(v),finite=int(np.isfinite(v).sum()),
                nonzero=int(np.count_nonzero(np.nan_to_num(v))),
                profile_sha256=hashlib.sha256(v.tobytes()).hexdigest(),
                status='author_t0_label_not_traceable_to_measured_raw_0h'))
pd.DataFrame(zrows).to_csv(OUT/'author_t0_rows.csv',index=False)

allc=pd.DataFrame(records)
assert not allc.duplicated(['modality','dataset','sample_id']).any()
allc.to_csv(OUT/'control_samples.csv',index=False,encoding='utf-8-sig')
group=['modality','dataset','cell_key','time_h','control_type','matrix_status']
pools=allc.groupby(group,dropna=False).agg(n_records=('sample_id','size'),
    n_batch_labels=('batch','nunique')).reset_index()
pools['pool_id']=['pool_'+str(i).zfill(3) for i in range(len(pools))]
pools.to_csv(OUT/'control_pools.csv',index=False,encoding='utf-8-sig')

# Cross-study links are candidates, with no sample-level pair evidence.
r=pools[pools.modality.eq('RNA')];p=pools[pools.modality.eq('protein') & ~pools.matrix_status.eq('missing_matrix_column')]
links=r.merge(p,on='cell_key',suffixes=('_rna','_protein'))
links['same_time']=links.time_h_rna.eq(links.time_h_protein)
links['same_control_label']=links.control_type_rna.eq(links.control_type_protein)
links['pairing_level']='cell_background_only_cross_study_candidate'
links['same_biospecimen_verified']=False
links['local_both_matrices']=~links.matrix_status_rna.str.contains('not_local')
links['eligibility']='requires_culture_vehicle_concentration_and_batch_review'
links.loc[~links.same_time,'eligibility']='time_mismatch_sensitivity_only'
links.to_csv(OUT/'candidate_correspondences.csv',index=False,encoding='utf-8-sig')

backgrounds=[]
for cell,g in links.groupby('cell_key'):
    same=g[g.same_time & g.time_h_rna.eq(24)]
    backgrounds.append(dict(cell_key=cell,rna_sources=';'.join(sorted(g.dataset_rna.unique())),
        protein_sources=';'.join(sorted(g.dataset_protein.unique())),
        has_same24h_candidate=bool(len(same)),
        has_local_same24h_candidate=bool(same.local_both_matrices.any()),
        verified_biospecimen_pairs=0))
pd.DataFrame(backgrounds).to_csv(OUT/'cell_backgrounds.csv',index=False,encoding='utf-8-sig')
matched24=links[links.same_time & links.time_h_rna.eq(24)]
summary=dict(audit_date='2026-11-20',scope='Existing local matrices and saved complete-extraction metadata; no cloud matrix download, no training.',
    verified_same_biospecimen_pairs=0,verified_raw_time0_RNA_protein_pairs=0,
    cell_background_candidate_upper_bound=links.cell_key.nunique(),
    same24h_cell_background_candidate_upper_bound=matched24.cell_key.nunique(),
    local_same24h_cell_background_candidate_upper_bound=matched24[matched24.local_both_matrices].cell_key.nunique(),
    ptds_same24h_backgrounds=sorted(matched24[matched24.dataset_protein.eq('PTDS')].cell_key.unique()),
    homogeneous_GSE99116_PTDS_backgrounds=sorted(matched24[(matched24.dataset_rna=='GSE99116') & (matched24.dataset_protein=='PTDS')].cell_key.unique()),
    homogeneous_LINCS_PTDS_backgrounds=sorted(matched24[matched24.dataset_rna.str.startswith('LINCS') & (matched24.dataset_protein=='PTDS')].cell_key.unique()),
    controls_by_dataset=allc.groupby(['modality','dataset']).size().rename('n_records').reset_index().to_dict('records'),
    numeric_checks=numeric_checks,author_t0_rows=len(zrows),author_t0_cell_labels=len(set(v['cell_key'] for v in zrows)),
    author_t0_unique_profiles=len(set(v['profile_sha256'] for v in zrows)),
    old_unipert_control_exclusion=legacy,
    limitations=['Candidate backgrounds are not verified independent paired biological states.',
      'No culture-condition or vehicle-concentration equivalence established between studies.',
      'DMSO, water, untreated, and unspecified controls are not pooled.',
      'Full PTDS intensity matrix is header-joined only; values and missingness need training QC.',
      'LINCS and C3A full matrices not present in searched project data paths; saved metadata/manifest only.',
      'No all-to-all replicate pairing is created. Extra assay sources do not increase biological background count.',
      'Author processed t0 labels are not evidence for measured raw t0 samples.'])
(OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,default=json_default),encoding='utf-8')
for path,info in sources.items():
    # Large raw files are identified by path/size; hash the small evidence tables.
    if info['bytes'] <= 30_000_000:
        with open(path,'rb') as f:
            info['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
(OUT/'source_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2,default=json_default),flush=True)
