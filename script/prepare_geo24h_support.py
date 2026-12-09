"""Freeze the five local proteome metadata sources and verified salt aliases.

Build-time only. Colab notebooks embed the resulting small snapshot, not matrices.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import re
import shutil
import time
import urllib.request
from urllib.parse import quote

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'colab/assets/geo24h_20261112'
OUT.mkdir(parents=True, exist_ok=True)
DATASETS = ['PTDS', 'Sun_breast', 'HepG2_Mississippi', 'Basu_FDA', 'HSP90beta']
sources = []
rows = []


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def source(relative, note):
    p = ROOT / relative
    sources.append({'path': relative, 'sha256': sha(p), 'note': note})
    return p


def add(dataset, sid, cell, drug, dose='', time_h=24, kind='single', control='',
        replicate='', batch='', time_evidence='sample_metadata', dose_evidence='sample_metadata', note=''):
    rows.append(dict(protein_dataset=dataset, protein_sample_id=str(sid), cell_line=str(cell),
                     drug_raw=str(drug), dose_uM=dose, time_h=time_h, treatment_kind=kind,
                     control_type=control, replicate=str(replicate), batch=str(batch),
                     time_evidence=time_evidence, dose_evidence=dose_evidence, note=note))


ptds_path = source('baseline/proteintalks/01_sample_info.xlsx', 'Original PTDS sample metadata; dose unit from paper.')
p = pd.read_excel(ptds_path).fillna('')
# Validate availability against the real matrix header without loading intensities.
import openpyxl
matrix_path = ROOT / 'baseline/proteintalks/02_protein_intensity_matrix.xlsx'
wb = openpyxl.load_workbook(matrix_path, read_only=True, data_only=True)
header = next(wb.active.iter_rows(values_only=True))
matrix_ids = {str(v).strip() for v in header[2:]}
wb.close()
missing = []
for x in p[p.Pert_Time.eq(24)].itertuples(index=False):
    sid = str(x.Sample_ID)
    if sid not in matrix_ids:
        missing.append(sid)
        continue
    ctrl = (str(x.Pert_Name1).lower() == 'no' and str(x.Pert_Name2).lower() in ['', 'no']
            and x.Pert_Does1 == 0 and x.Pert_Does2 in ['', 0])
    combo = str(x.Drug_Type) == 'combo' and not ctrl
    drug = f'{x.Pert_Name1} + {x.Pert_Name2}' if combo else x.Pert_Name1
    add('PTDS', sid, x.Cell_Line, drug, '' if combo else x.Pert_Does1,
        kind='control' if ctrl else ('combination' if combo else 'single'),
        control='no_drug_vehicle_unresolved' if ctrl else '', replicate=x.BioRep,
        batch=x.Machine, dose_evidence='numeric_sample_metadata; unit_uM_from_paper',
        note='Machine is an instrument label, not a proven matched control batch.')
assert not missing, f'PTDS 24 h samples absent from intensity header: {missing}'
sources.append({'path': str(matrix_path.relative_to(ROOT)), 'sha256': '',
                'note': 'Header-only availability check: all 5063 metadata entries at 24 h are present.'})

sun = pd.read_csv(source('outputs/weekly_report/worklog_assets/sun_mmc3_column_inventory_20261109.csv',
                        'Existing audited header inventory of data/mmc3/mmc3.xlsx; no inferred doses.')).fillna('')
for x in sun[sun.time.eq(24)].itertuples(index=False):
    add('Sun_breast', x.column, x.cell, {'EV': 'Everolimus', 'LA': 'Lapatinib', 'MK': 'MK-2206'}[x.drug], replicate=x.rep,
        dose_evidence='cell_specific_IC50_numeric_value_not_resolved',
        note=f'Source drug label {x.drug}; three drugs confirmed in https://pmc.ncbi.nlm.nih.gov/articles/PMC10392136/ . t0 CTRL excluded from strict 24 h scope.')

hep = pd.read_csv(source('outputs/weekly_report/worklog_assets/hepg2_local_sample_inventory_20261109.csv',
                        'Existing audited obs inventory of data/hepg2/raw.h5ad.')).fillna('')
source('data/hepg2-drug-proteome-msv000101671/README.md', '24 h and 10 uM supported at study level, not per-row h5ad fields.')
for x in hep.to_dict('records'):
    if x['sample_type'] not in ['Drug', 'Control'] or x['drug'] == 'Drug':
        continue
    ctrl = x['sample_type'] == 'Control'
    add('HepG2_Mississippi', x['_index'], 'HepG2', x['drug'], '' if ctrl else 10,
        kind='control' if ctrl else 'single', control='DMSO' if ctrl else '', batch=x['batch'],
        time_evidence='study_level_methods', dose_evidence='study_level_methods',
        note='QC/DFO and generic unidentified Drug row excluded; no per-row timing fields in h5ad.')

basu = pd.read_csv(source('data/hepg2-degrader-proteome-basu2026/verification/FDA_metadata_control_verified.csv',
                         'FDA 78 treated and 18 verified DMSO; HepG2 C3a is not collapsed into parental HepG2.')).fillna('')
for x in basu.to_dict('records'):
    ctrl = x['sample_type_verified'] != 'drug_treated'
    add('Basu_FDA', x['sample_id'], 'HepG2 C3a', x['Drug_verified'], '' if ctrl else 10,
        kind='control' if ctrl else 'single', control='DMSO' if ctrl else '', batch=x['MS.Batch'],
        time_evidence='study_level_methods', dose_evidence='study_level_methods')

hsp = pd.read_csv(source('data/breast-hsp90beta-reynolds2025/processed/20261109/sample_metadata.csv',
                        'Technical replicates merged; biological replicates retained.')).fillna('')
for x in hsp.to_dict('records'):
    if float(x['duration_h']) != 24 or str(x['included']).lower() not in ['true', '1']:
        continue
    ctrl = x['sample_type'] == 'vehicle_control'
    add('HSP90beta', x['sample_id'], x['cell_line'], x['drug'], x['drug_concentration_uM'],
        kind='control' if ctrl else 'single', control='DMSO' if ctrl else '', replicate=x['biological_replicate'])

pd.DataFrame(rows).to_csv(OUT / 'proteome_samples_24h.csv.gz', index=False, compression='gzip')

# Only the salt/parent equivalences that are relevant to these two RNA files.
# Verify the exact PubChem parent CID, not similarity or drug mechanism.

aliases = {
    'Afatinib Dimaleate': 'Afatinib', 'Bosutinib Monohydrate': 'Bosutinib',
    'Dasatinib Hydrate': 'Dasatinib', 'Lapatinib Ditosylate Hydrate': 'Lapatinib',
    'Neratinib Maleate': 'Neratinib', 'Sorafenib Tosylate': 'Sorafenib',
    'Sunitinib Malate': 'Sunitinib', 'Ribociclib Succinate': 'Ribociclib',
}
cache_path = OUT / 'pubchem_properties.json'
cache = json.loads(cache_path.read_text(encoding='utf-8')) if cache_path.exists() else {}


def lookup(name):
    if name not in cache:
        url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/' + quote(name, safe='') + '/property/InChI,InChIKey/JSON'
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=25) as f:
                    obj = json.load(f)
                values = obj['PropertyTable']['Properties']
                assert len(values) == 1, f'Ambiguous PubChem identity: {name}'
                cache[name] = dict(values[0], source_url=url)
                cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=2), encoding='utf-8')
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2)
        time.sleep(.25)
    return cache[name]


def parent_cid(prop):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{prop['CID']}/cids/JSON?cids_type=parent"
    if 'parent_cids' not in prop:
        with urllib.request.urlopen(url, timeout=25) as f:
            obj = json.load(f)
        prop['parent_cids'] = obj['IdentifierList']['CID']
        prop['parent_source'] = url
        cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=2), encoding='utf-8')
        time.sleep(.25)
    assert len(prop['parent_cids']) == 1, f'Ambiguous parent: {prop}'
    return prop['parent_cids'][0]


verified = []
for alias, parent in aliases.items():
    a, b = lookup(alias), lookup(parent)
    ka, kb = parent_cid(a), parent_cid(b)
    assert ka and ka == kb, f'Structure mismatch: {alias} -> {parent}'
    verified.append(dict(alias=alias, parent=parent, alias_cid=a['CID'], parent_cid=b['CID'],
                         verified_parent_cid=ka, parent_inchikey=b['InChIKey'],
                         evidence='PubChem_exact_parent_CID_salt_parent_equivalence',
                         alias_source=a['source_url'], parent_source=b['source_url'],
                         parent_relation_source=a['parent_source']))
    print('VERIFIED', alias, '->', parent, flush=True)
(OUT / 'drug_aliases_verified.json').write_text(json.dumps(verified, ensure_ascii=False, indent=2), encoding='utf-8')

rna_inputs = {}
for acc, folder, name in [('GSE186341', 'GSE18', 'GSE186341_HCC1143_dream_counts.csv'),
                           ('GSE99116', 'GSE99', 'GSE99116_RPKM_acute.csv')]:
    path = ROOT / 'data' / folder / name / name
    rna_inputs[acc] = {'filename': name, 'sha256_uncompressed': sha(path), 'size': path.stat().st_size}
    shutil.copy2(ROOT / 'tmp/rna24_geo' / f'{acc}_family.soft.gz', OUT / f'{acc}_family.soft.gz')

manifest = dict(snapshot_date='2026-11-12', datasets=DATASETS, sources=sources, rna_inputs=rna_inputs,
                rule='cell + verified drug identity + 24 h; dose not required to match; single agents only',
                snapshot_counts=pd.DataFrame(rows).groupby('protein_dataset').size().to_dict())
manifest['asset_sha256'] = {p.name: sha(p) for p in OUT.iterdir() if p.is_file() and p.name != 'source_manifest.json'}
(OUT / 'source_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
print('SNAPSHOT', manifest['snapshot_counts'])
