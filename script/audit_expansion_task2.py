"""Task 2 expansion inventory: metadata and three streamed RNA columns only.

Reads existing local sources; does not download, train, construct pairs, or alter
the established 920-model cohort. All products have a task2 prefix.
"""
from pathlib import Path
import csv
import hashlib
import io
import json
import re
import sys
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/data-expansion-audit-2026-11-22'
OUT.mkdir(parents=True, exist_ok=True)
sys.path.append(str(ROOT / 'tmp/rna24_deps'))
import h5py

sources = {}


def source(name):
    p = ROOT / name
    sources[name] = {'bytes': p.stat().st_size}
    if p.stat().st_size < 10_000_000:
        sources[name]['sha256'] = hashlib.sha256(p.read_bytes()).hexdigest()
    return p


def read(name, **kwargs):
    return pd.read_csv(source(name), **kwargs)


def canon(value):
    v = re.sub('[^A-Z0-9]', '', str(value).upper())
    return {'M231': 'MDAMB231', 'M468': 'MDAMB468', 'ZR75': 'ZR751'}.get(v, v).removesuffix('ATCC')


def save_json(name, data):
    (OUT / name).write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding='utf-8')


annotations = read('data/procan-task2/raw/model_list_20261013.csv').fillna('').set_index('model_id')
paired = read('data/procan-task2/processed/paired_samples.csv')
eligible = set(paired.loc[paired.eligible, 'model_id'])
controls = read('reports/initial-state-audit-2026-11-20/control_samples.csv')
pools = read('reports/initial-state-audit-2026-11-20/control_pools.csv')
old_links = read('reports/initial-state-audit-2026-11-20/candidate_correspondences.csv')
missing_rna = read('reports/procan-task2-2026-11-20/protein_models_without_merged_rna.csv')
original_summary = json.loads(source('reports/procan-task2-2026-11-20/qc_summary.json').read_text())
old_summary = json.loads(source('reports/initial-state-audit-2026-11-20/summary.json').read_text())

# Read matrix identifiers, never materialize the full RNA/protein arrays.
rna_zip = source('data/procan-task2/raw/rnaseq_merged_20260323.zip')
rna_member = 'rnaseq_merged_rsem_tpm_20260323.csv'
with zipfile.ZipFile(rna_zip) as z:
    with z.open(rna_member) as f:
        rr = csv.reader(io.TextIOWrapper(f))
        rna_ids, rna_names, rna_sources = [next(rr)[3:] for _ in range(3)]
rna_header = pd.DataFrame({'model_id': rna_ids, 'rna_name': rna_names, 'rna_source': rna_sources})
rna_set = set(rna_ids)
protein_ids = []
with zipfile.ZipFile(source('data/procan-task2/raw/Proteomics_20250211.zip')) as z:
    with z.open('Protein_matrix_averaged_20250211.tsv') as f:
        stream = io.TextIOWrapper(f)
        for _ in range(3): next(stream)
        for line in stream:
            if line.strip(): protein_ids.append(line.split('\t', 2)[1])
assert len(protein_ids) == len(set(protein_ids)) == 948
assert len(rna_ids) == len(rna_set) == 1898
assert set(protein_ids) & rna_set == set(paired.model_id)
assert set(protein_ids) - rna_set == set(missing_rna.model_id)
assert len(eligible) == 920

official, aliases = {}, {}
for mid, row in annotations.iterrows():
    official.setdefault(canon(row.model_name), set()).add(mid)
    for v in re.split('[;,|]', row.synonyms):
        if v: aliases.setdefault(canon(v), set()).add(mid)
    if row.CCLE_ID:
        aliases.setdefault(canon(row.CCLE_ID.split('_')[0]), set()).add(mid)


def resolve(value):
    key = canon(value)
    matches = official.get(key, set()) or aliases.get(key, set())
    assert len(matches) <= 1, (value, matches)
    return next(iter(matches), '')


# Reproduce existing union-by-patient/parent grouping; do not assign new splits.
parent = {i: i for i in annotations.index}


def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


def union(a, b):
    a, b = find(a), find(b)
    parent[max(a, b)] = min(a, b)


for patient_id, group in annotations[annotations.patient_id.ne('')].groupby('patient_id'):
    for mid in group.index[1:]: union(group.index[0], mid)
for mid, row in annotations.iterrows():
    if row.parent_id in parent: union(mid, row.parent_id)
assert all(find(r.model_id) == r.group_id for _, r in paired.iterrows())
original_groups = {find(i) for i in eligible}
controls['normalized_cell_key'] = controls.cell_key.map(canon)
controls['model_id'] = controls.cell_key.map(resolve)
controls['identity_key'] = controls.apply(lambda r: r.model_id or r.normalized_cell_key, axis=1)
controls['in_eligible_procan920'] = controls.model_id.isin(eligible)
controls['has_procan_rna'] = controls.model_id.isin(rna_set)
protein = controls[controls.modality.eq('protein') & controls.matrix_status.ne('missing_matrix_column')].copy()
rna = controls[controls.modality.eq('RNA')].copy()
source_cells = protein.groupby(['dataset', 'identity_key']).agg(
    model_id=('model_id', 'first'), cell_labels=('cell_key', lambda s: ';'.join(sorted(set(s)))),
    n_control_records=('sample_id', 'size'), time_labels=('time_h', lambda s: ';'.join(map(str, sorted(set(s))))),
    control_types=('control_type', lambda s: ';'.join(sorted(set(s)))),
    has_procan_rna=('has_procan_rna', 'first'),
    in_eligible_procan920=('in_eligible_procan920', 'first')).reset_index()
source_cells['new_identity_candidate'] = source_cells.has_procan_rna & ~source_cells.in_eligible_procan920
source_cells['pairing_status'] = 'cross_study_cell_identity_candidate_only_not_verified_biological_state'
source_cells.to_csv(OUT / 'task2_protein_source_cells.csv', index=False, encoding='utf-8-sig')

inventory = []
for key, rows in controls.groupby('identity_key'):
    mid = rows.model_id.iloc[0]
    inventory.append(dict(identity_key=key, model_id=mid, cell_labels=';'.join(sorted(set(rows.cell_key))),
        rna_sources=';'.join(sorted(set(rows.loc[rows.modality.eq('RNA'), 'dataset']))),
        protein_sources=';'.join(sorted(set(rows.loc[rows.modality.eq('protein'), 'dataset']))),
        procan_rna_available=mid in rna_set, in_eligible_procan920=mid in eligible,
        model_name=annotations.at[mid, 'model_name'] if mid else '',
        rrid=annotations.at[mid, 'RRID'] if mid else '',
        stable_identity_resolution='official_name_first_then_curated_synonym_or_CCLE' if mid else 'no_unique_current_ProCan_metadata_match'))
pd.DataFrame(inventory).to_csv(OUT / 'task2_identity_coverage.csv', index=False, encoding='utf-8-sig')

candidate_ids = set(source_cells.loc[source_cells.new_identity_candidate, 'model_id'])
assert candidate_ids == {'SIDM00314', 'SIDM00897', 'SIDM00904'}
candidates = annotations.loc[sorted(candidate_ids)].reset_index().merge(rna_header, on='model_id')
keep = ['model_id', 'model_name', 'synonyms', 'species', 'RRID', 'BROAD_ID', 'parent_id', 'patient_id',
        'sample_id', 'model_treatment', 'model_relations_comment', 'rna_name', 'rna_source']
candidates = candidates[keep]
candidates['group_id'] = candidates.model_id.map(find)
candidates['eligible_relatives'] = candidates.group_id.map(
    lambda g: ';'.join(sorted(i for i in eligible if find(i) == g)))
candidates['new_independent_group'] = ~candidates.group_id.isin(original_groups)
detail = []
for _, row in candidates.iterrows():
    rows = protein[protein.model_id.eq(row.model_id)]
    item = row.to_dict()
    item.update(protein_sources=sorted(set(rows.dataset)), n_protein_control_measurements=len(rows),
        protein_control_types=sorted(set(rows.control_type)), protein_time_h=sorted(set(rows.time_h)),
        protein_sample_ids=rows.sample_id.tolist(),
        n_canonical_measurement_labels=int(rows.canonical_measurement_id.nunique()),
        pairing_status='candidate_only_requires_platform_control_culture_and_missingness_QC',
        same_biospecimen_verified=False, verified_added_training_states=0,
        replicate_warning='measurement count is not a number of new cell identities')
    detail.append(item)

# Fresh checks of actual control metadata, without full numeric proteome loads.
def h5_array(obj):
    if isinstance(obj, h5py.Group):
        cat = h5_array(obj['categories']); code = obj['codes'][:]
        return np.array([cat[i] if i >= 0 else None for i in code], dtype=object)
    return obj.asstr()[:] if obj.dtype.kind in 'OSU' else obj[:]


with h5py.File(source('data/hepg2/raw.h5ad')) as f:
    st = h5_array(f['obs']['sample_type']); idx = h5_array(f['obs']['_index'])
    actual = set(idx[st == 'Control'])
    assert actual == set(protein.loc[protein.dataset.eq('HepG2_Mississippi'), 'sample_id'])
sun = read('outputs/weekly_report/worklog_assets/sun_mmc3_column_inventory_20261109.csv')
assert set(sun.loc[sun.drug.eq('CTRL'), 'column']) == set(protein.loc[protein.dataset.eq('Sun_breast'), 'sample_id'])
source('data/mmc3/mmc3.xlsx')

# Three model columns, all genes, chunked; source is gene-by-model, not model-by-gene.
positions = sorted((rna_ids.index(mid) + 3, mid) for mid in candidate_ids)
qcs = {mid: dict(n_genes=0, n_finite=0, n_positive=0, n_infinite=0, minimum=None, maximum=None)
       for _, mid in positions}
print('Streaming three candidate RNA columns for numeric QC', flush=True)
with zipfile.ZipFile(rna_zip) as z:
    with z.open(rna_member) as f:
        reader = pd.read_csv(f, skiprows=4, header=None, usecols=[p for p, _ in positions],
                             chunksize=2048, dtype=float)
        for chunk in reader:
            for pos, mid in positions:
                values = chunk[pos].to_numpy()
                finite = values[np.isfinite(values)]
                q = qcs[mid]
                q['n_genes'] += len(values)
                q['n_finite'] += int(np.isfinite(values).sum())
                q['n_positive'] += int((values > 0).sum())
                q['n_infinite'] += int(np.isinf(values).sum())
                if len(finite):
                    q['minimum'] = min(q['minimum'], float(finite.min())) if q['minimum'] is not None else float(finite.min())
                    q['maximum'] = max(q['maximum'], float(finite.max())) if q['maximum'] is not None else float(finite.max())
for item in detail:
    q = qcs[item['model_id']]
    q['passes_existing_rna_count_thresholds'] = q['n_positive'] >= 5000 and q['n_finite'] >= 10000 and not q['n_infinite']
    q['scale'] = 'as-stored values in downloaded RSEM TPM wide table; no transformation applied; this audit checks positive/finite counts and does not infer scale from filename'
    item['rna_numeric_qc'] = q
    assert q['n_genes'] == original_summary['rna_features']
save_json('task2_new_identity_candidates.json', detail)
candidates.to_csv(OUT / 'task2_new_identity_metadata.csv', index=False, encoding='utf-8-sig')

# A missing model cannot be rescued by an unrelated RNA control with a similar name.
rna_control_ids = set(rna.model_id) - {''}
missing_rna['audited_other_rna_control_found'] = missing_rna.model_id.isin(rna_control_ids)
missing_rna['resolution_scope'] = 'existing_initial_state_control_inventory_only; no hypothetical external profiles'
missing_rna.to_csv(OUT / 'task2_procan25_missing_rna_rescue.csv', index=False, encoding='utf-8-sig')
assert not missing_rna.audited_other_rna_control_found.any()

source_summary = []
for dataset, rows in source_cells.groupby('dataset'):
    source_summary.append(dict(dataset=dataset, n_control_measurements=int(rows.n_control_records.sum()),
        n_distinct_identities=len(rows), n_with_procan_rna=int(rows.has_procan_rna.sum()),
        n_already_in_eligible920=int(rows.in_eligible_procan920.sum()),
        n_new_identity_candidates=int(rows.new_identity_candidate.sum()),
        new_identity_candidate_labels=rows.loc[rows.new_identity_candidate, 'cell_labels'].tolist(),
        note='counts are source-specific; do not sum overlapping identities or treat replicate controls as pairs'))

prdb = read('data/prdb/PRDBTISSUE_4236_proteins_aggregated.csv')
prdb_info = dict(path='data/prdb/PRDBTISSUE_4236_proteins_aggregated.csv', shape=list(prdb.shape),
    columns=list(prdb.columns), reason_excluded='protein-entry aggregate table; no per-cell-line sample matrix or paired RNA identifiers; filename 4236 is not verified task2 sample count')
identity_evidence = annotations.loc[['SIDM00904', 'SIDM01237'],
    ['model_name', 'synonyms', 'species', 'RRID', 'BROAD_ID', 'parent_id', 'patient_id', 'sample_id', 'model_relations_comment']].reset_index().to_dict('records')
lincs_manifests = [json.loads(source(f'reports/drive-run-audit-20261113/{name}__COMPLETE.json').read_text())
                   for name in ['lincs1', 'lincs2']]
mcf10a_rna = rna[rna.normalized_cell_key.eq('MCF10A')]
summary = dict(audit_date='2026-11-22', task='baseline RNA -> baseline mass-spectrometry protein',
    strict_existing_eligible_identities=len(eligible), strict_existing_groups=len(original_groups),
    strict_new_verified_training_pairs=0, strict_total_eligible_identities=len(eligible),
    raw_procan_protein_identities=len(protein_ids), raw_procan_rna_identities=len(rna_ids),
    raw_procan_identity_intersection=len(paired), raw_rna_without_procan_protein=len(rna_set-set(protein_ids)),
    procan_protein_without_rna=len(missing_rna), rescued_from_audited_other_rna_controls=0,
    new_local_identity_candidates=len(candidate_ids), conditional_identity_total=len(eligible | candidate_ids),
    conditional_independent_group_total=len({find(i) for i in eligible | candidate_ids}),
    conditional_increment_in_independent_groups=len({find(i) for i in candidate_ids}-original_groups),
    new_candidates_all_rna_numeric_thresholds_pass=all(x['rna_numeric_qc']['passes_existing_rna_count_thresholds'] for x in detail),
    source_cell_candidates_with_procan_rna=int(source_cells.has_procan_rna.sum()),
    distinct_protein_identities_with_procan_rna=int(source_cells.loc[source_cells.has_procan_rna, 'model_id'].nunique()),
    protein_source_inventory=source_summary,
    saved_initial_audit_candidates=dict(backgrounds=old_summary['cell_background_candidate_upper_bound'],
        same24h_backgrounds=old_summary['same24h_cell_background_candidate_upper_bound'],
        local_same24h_backgrounds=old_summary['local_same24h_cell_background_candidate_upper_bound'],
        status='candidate backgrounds, not additive independent paired states'),
    additional_remote_candidate=dict(cell='MCF10A', protein_control_measurements=5,
        rna_sources=['LINCS_GSE92742', 'LINCS_GSE70138'],
        rna_control_measurements=len(mcf10a_rna),
        rna_DMSO_control_measurements=int(mcf10a_rna.control_type.eq('DMSO').sum()),
        rna_feature_scope=lincs_manifests[0]['feature_scope'], rna_level=lincs_manifests[0]['level'],
        remote_completion_manifests_verified=all(m['complete'] for m in lincs_manifests),
        conditional_total_if_remote_matrix_and_cross_platform_QC_pass=924,
        status='additional cloud-backed candidate; this task2 audit has cached completion/sample metadata, not local numeric RNA; excluded from main 923',
        limitations=['No current ProCan model ID match; independently verify MCF10A identity before admission.',
            '978 measured L1000 landmark genes are not the full ProCan RNA panel; require a separate shared-feature/scale experiment.',
            'DMSO controls and H2O controls remain separate; no cross-study culture/solvent-concentration equivalence established.',
            'Remote RNA numeric and batch QC not rerun in this audit; no 924-sample training cohort built.']),
    hepg2_c3a_identity_evidence=identity_evidence, prdb_exclusion=prdb_info,
    rules=['No perturbed sample is reused as an initial state.',
        'Drug count is not a task2 expansion axis.',
        'Cell line identity is distinct from independent biological state and patient/lineage group.',
        'DMSO/vehicle and untreated are separate; no culture or solvent equivalence established.',
        'The existing 920 are cross-assay cell-line identities, not same-biospecimen pairs.',
        'Use same group/split for HepG2+C3A and SKBR3+AU565 if candidates are later admitted.',
        'No current split or source matrix changed; no candidate is declared ready for training.',
        '1900 paired states cannot be produced from 1898 RNA profiles without corresponding measured MS labels.'])
save_json('task2_summary.json', summary)
save_json('task2_sources.json', sources)
save_json('task2_verification.json', dict(assertions='passed', raw_matrix_header_intersection_verified=True,
    candidate_rna_columns_streamed=len(candidate_ids), cached_control_evidence_used=True,
    fresh_HepG2_control_metadata_join=True, fresh_Sun_control_inventory_join=True,
    full_protein_numeric_QC_rerun=False, training_run=False, source_data_mutated=False))
(OUT / 'task2_readout.txt').write_text('''任务2现有数据扩充审计（2026-11-22）

任务定义：未受药物扰动的初始RNA -> 初始MS蛋白。药物种类不是本任务的扩充维度；对照重复不能计为新细胞身份。

现有通过QC的数据仍是920个细胞身份 / 920个亲缘组。本审计未新增已验证训练配对。
完整源矩阵标识复核：蛋白948、RNA1898、原始交集923；其中920通过既有QC。975个RNA身份缺ProCan蛋白，25个蛋白身份缺合并RNA；25个缺失RNA身份在已审计其他RNA对照中均未找到。

新的本地跨研究候选只有3个；与原有920合并的条件上限是923身份 / 921亲缘组。这个923与原始矩阵交集923含义不同。
- Hep-G2 (SIDM00904 / CVCL_0027)：Broad RNA；HepG2_Mississippi有23个DMSO、24h蛋白对照测量。与现有C3A同patient_id，C3A的parent_id指向Hep-G2，必须同组划分。
- SK-BR-3 (SIDM00897 / CVCL_0033)：Broad RNA；Sun有3个CTRL t0测量。与现有AU565同patient_id，必须同组划分。
- ZR-75-1 (SIDM00314 / CVCL_0588)：Broad RNA；Sun有3个CTRL t0测量。YMB-1/YMB-1-E属于该亲缘组但均不在eligible920，因此增加1个亲缘组。
三者RNA均逐基因流式检查41145行，36439个有限值、无infinity；正值基因分别20714、22647、20813。读取源宽表现存值，未再次取log。RNA计数阈值通过不等于跨研究蛋白/培养条件QC完成。

来源盘点（数字不能直接相加）：PTDS 1116个矩阵有列的对照测量覆盖17身份，全部已在920；HSP90beta 15对照覆盖3身份，MDA-MB-231/468已在920，MCF10A为后备候选；Basu 18对照只覆盖C3A且已在920；Sun 32测量覆盖9身份，其中8有ProCan RNA、6已在920、2是上述新候选；HepG2 23测量只覆盖上述1个新身份。
与ProCan RNA可匹配29个“蛋白来源×身份”组合，去重后21身份，其中18已在920、3为新候选。不能将29来源组合视为29个新增独立初始状态。

后备第4候选MCF10A：HSP90beta有5个DMSO 24h蛋白对照；LINCS已完成提取记录含228个RNA对照，其中209为DMSO，另19个H2O不能混合。既有远端RNA矩阵经主审计确认时，可讨论条件上限924身份；本任务2未重新读取该远端RNA矩阵。LINCS只有978个测量landmark、Level 3归一化表达，不能直接按ProCan全基因TPM面板拼接，需要独立的共同基因/尺度方案、身份、批次和培养条件QC。主候选923未包含MCF10A。

Hep-G2与C3A是两个不同模型：SIDM00904/CVCL_0027 和 SIDM01237/CVCL_1098；均Homo sapiens但有亲缘关系。不得把Basu的C3A计成额外HepG2。
MX1未找到已审计RNA匹配；PRDBTISSUE文件实际为22162蛋白条目×8字段的聚合表，没有细胞样本轴或配对RNA，文件名4236不能算任务2样本。
旧initial-state审计的12个候选背景、11个同24h背景、8个本地同24h背景是跨研究候选，不能加到920。

所有新增项均待跨平台/蛋白缺失率、培养条件、vehicle浓度及批次审查；DMSO/vehicle不等于untreated，也没有同一biospecimen证据。当前920本身的配对层级也是cell-line identity，而非同一生物样本。
没有根据RNA单模态或药物样本虚构约1900个配对；没有下载、训练或修改原矩阵、既有划分、周报。
机器可复核证据：task2_summary.json、task2_new_identity_candidates.json、task2_protein_source_cells.csv、task2_identity_coverage.csv、task2_procan25_missing_rna_rescue.csv、task2_sources.json、task2_verification.json。
''', encoding='utf-8')
print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
