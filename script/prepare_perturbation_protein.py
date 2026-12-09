"""Prepare observed PTDS 24 h single-drug protein outcomes; never fit a model.

Stream OOXML because the source stores millions of numeric shared strings.
No author expr rows, zero-hour rows, imputation or learned feature filter is used.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import warnings
import zipfile

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pandas as pd
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def clean(element):
    element.clear()
    while element.getprevious() is not None:
        del element.getparent()[0]


def absent(s):
    return s.isna() | s.astype(str).str.strip().str.lower().isin(['', 'no', 'none', 'nan'])


def column_index(address):
    n = 0
    for c in address:
        if not c.isalpha():
            break
        n = n * 26 + ord(c) - 64
    return n - 1


def stream_matrix(path, sample_ids, out):
    """Return selected samples x all proteins with NaNs preserved."""
    with zipfile.ZipFile(path) as z:
        with z.open('xl/worksheets/sheet1.xml') as f:
            for _, row in ET.iterparse(f, events=['end'], tag=NS+'row'):
                header_strings = {int(c.findtext(NS+'v')) for c in row if c.get('t') == 's'}
                break
        with z.open('xl/sharedStrings.xml') as f:
            ctx = ET.iterparse(f, events=['start'])
            _, root = next(ctx)
            count = int(root.get('uniqueCount'))
            del ctx
        cache = out / 'shared_strings_numeric.float32'
        numbers = np.memmap(cache, dtype='float32', mode='w+', shape=(count,))
        numbers[:] = np.nan
        words = {}
        with z.open('xl/sharedStrings.xml') as f:
            for idx, (_, e) in enumerate(ET.iterparse(f, events=['end'], tag=NS+'si')):
                value = ''.join(e.itertext())
                try:
                    numbers[idx] = float(value)
                except ValueError:
                    words[idx] = value
                if idx in header_strings:
                    words[idx] = value
                clean(e)
                if idx and idx % 2000000 == 0:
                    print(f'shared strings {idx:,}/{count:,}', flush=True)
        assert idx + 1 == count
        numbers.flush()

        def text_value(c):
            value = c.findtext(NS+'v')
            if c.get('t') == 's':
                i = int(value)
                return words.get(i, str(float(numbers[i])))
            if c.get('t') == 'inlineStr':
                return ''.join(c.itertext())
            return value

        features, rows = [], []
        kept_ids, pick, header = [], {}, []
        unknown_values = {}
        with z.open('xl/worksheets/sheet1.xml') as f:
            for rownum, (_, e) in enumerate(ET.iterparse(f, events=['end'], tag=NS+'row')):
                if rownum == 0:
                    header = [text_value(c) for c in e]
                    # Header numeric IDs are shared strings, preserving their original representation.
                    for c in e:
                        col = column_index(c.get('r'))
                        value = text_value(c)
                        if value in sample_ids:
                            assert value not in kept_ids, f'duplicate matrix sample {value}'
                            pick[col] = len(kept_ids)
                            kept_ids.append(value)
                    print(f'selected {len(kept_ids)} matrix columns of {len(header)-2}', flush=True)
                else:
                    vector = np.full(len(kept_ids), np.nan, dtype='float32')
                    fid = gene = None
                    for c in e:
                        col = column_index(c.get('r'))
                        if col == 0:
                            fid = text_value(c)
                        elif col == 1:
                            gene = text_value(c)
                        elif col in pick:
                            value = c.findtext(NS+'v')
                            if value is None:
                                continue
                            if c.get('t') == 's':
                                si = int(value)
                                vector[pick[col]] = numbers[si]
                                if not np.isfinite(numbers[si]) and si in words and words[si].strip():
                                    unknown_values[words[si]] = unknown_values.get(words[si], 0) + 1
                            else:
                                try:
                                    vector[pick[col]] = float(value)
                                except ValueError:
                                    unknown_values[value] = unknown_values.get(value, 0) + 1
                    features.append({'feature_id': fid, 'gene_name': gene})
                    rows.append(vector)
                    if rownum % 500 == 0:
                        print(f'protein rows {rownum:,}', flush=True)
                clean(e)
        del numbers
        cache.unlink()
    x = np.stack(rows, axis=1)
    del rows
    return x, kept_ids, pd.DataFrame(features), {
        'matrix_header': header[:2], 'matrix_sample_columns': len(header)-2,
        'shared_string_count': count, 'nonnumeric_selected_values': unknown_values,
    }


def author_drug_features(out, metadata, feature_ids):
    """Map only explicit single-drug label rows; do not ingest author expr."""
    base = ROOT / 'data/proteintalks/PTV1_dataset_20261015'
    prefix = 'allcelltype_drugpair_crossdrug_'
    paths = {k: base / (prefix+k+'.csv') for k in ['loo_label', 'drug_fp_phychem_A']}
    mapped, conflicts = {}, []
    with open(paths['loo_label'], newline='') as lf, open(paths['drug_fp_phychem_A'], newline='') as ff:
        for label, fp in zip(csv.reader(lf), csv.reader(ff), strict=True):
            match = re.fullmatch(r'(.+)_(#\d+)', label[0])
            if not match:
                continue
            drug_id = match.group(2)
            fp = np.fromstring(fp[0].strip().strip('[]'),sep=',',dtype='float32')
            assert len(fp) == 935, (drug_id,len(fp))
            if drug_id in mapped:
                if not np.array_equal(mapped[drug_id], fp, equal_nan=True):
                    conflicts.append(drug_id)
            else:
                mapped[drug_id] = fp
    conflicts = sorted(set(conflicts))
    for k in conflicts:
        mapped.pop(k)
    ids = sorted(set(metadata.drug_id) & set(mapped))
    groups, full_groups = {}, {}
    for k in ids:
        groups.setdefault(hashlib.sha256(mapped[k][:881].tobytes()).hexdigest(), []).append(k)
        full_groups.setdefault(hashlib.sha256(mapped[k].tobytes()).hexdigest(), []).append(k)
    canonical = {k: min(group) for group in groups.values() for k in group}
    names = [metadata.loc[metadata.drug_id.eq(k), 'drug'].iloc[0] for k in ids]
    chemical_ids = [canonical[k] for k in ids]
    vectors = np.stack([mapped[k] for k in ids])
    np.savez_compressed(out/'drug_features.npz', drug_ids=np.asarray(ids),
                        drug_names=np.asarray(names,dtype=str), features=vectors[:,:881],
                        full935=vectors,
                        chemical_ids=np.asarray(chemical_ids,dtype=str))
    pd.DataFrame({'drug_id':ids,'drug':names,'chemical_id':chemical_ids}).to_csv(out/'drugs.csv', index=False)
    return {'n_drugs': len(ids), 'fingerprint_physchem_dimensions': vectors.shape[1],
            'model_feature_dimensions': 881,
            'model_feature_rule': 'Use complete 881-bit fingerprints only; full935 retains missing physicochemical descriptors for audit and is not a model input.',
            'excluded_conflicting_ids': conflicts,
            'same_fingerprint_id_groups': [g for g in groups.values() if len(g)>1],
            'same_full_descriptor_id_groups': [g for g in full_groups.values() if len(g)>1],
            'chemical_id_rule': 'Conservative split group: stable Pert_ID, using lexicographically smallest ID within any identical 881-bit fingerprint group. Equal fingerprints do not assert chemical identity.',
            'target_vectors_used': False,
            'missing_descriptor_values': int(np.isnan(vectors).sum()),
            'drugs_with_missing_descriptors': [ids[i] for i in range(len(ids)) if not np.isfinite(vectors[i]).all()],
            'missing_drug_ids': sorted(set(metadata.drug_id)-set(ids)),
            'identity_rule': 'Exact #numeric drug identifier from single-drug author loo_label; all matching rows must agree.',
            'source_files': {k: {'path': str(p.relative_to(ROOT)), 'sha256': sha256(p)} for k,p in paths.items()}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=ROOT/'data/perturbation-baselines-2026-11-20/task3')
    parser.add_argument('--finalize-existing', action='store_true', help='Resume after source arrays and raw_extraction_audit are written.')
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    if args.finalize_existing:
        finalize_existing(out)
        return
    meta_path = ROOT/'baseline/proteintalks/01_sample_info.xlsx'
    matrix_path = ROOT/'baseline/proteintalks/02_protein_intensity_matrix.xlsx'
    d = pd.read_excel(meta_path)
    d.Sample_ID = d.Sample_ID.astype(str)
    assert not d.Sample_ID.duplicated().any()
    is_control = d.Pert_Name1.eq('no') & absent(d.Pert_Name2)
    single = ~absent(d.Pert_Name1) & absent(d.Pert_Name2) & d.Drug_Type.eq('single')
    selection = d.Pert_Time.eq(24) & (is_control | single)
    d['exclusion_reason'] = np.where(~d.Pert_Time.eq(24), 'not_24h', np.where(~(is_control|single), 'not_single_drug_or_control', ''))
    chosen = d[selection].copy()
    x, ids, features, parse_audit = stream_matrix(matrix_path, set(chosen.Sample_ID), out)
    features['source_row'] = np.arange(2, len(features)+2)
    features['feature_row_id'] = ['PTDS_protein_row_'+str(i) for i in features.source_row]
    features = features.rename(columns={'feature_id':'uniprot_id'})
    features['feature_id'] = features.source_row.astype(str)+'|'+features.uniprot_id.astype(str)
    missing_ids = set(chosen.Sample_ID) - set(ids)
    d.loc[d.Sample_ID.isin(missing_ids), 'exclusion_reason'] = 'missing_matrix_column'
    chosen = chosen[chosen.Sample_ID.isin(ids)].copy()
    chosen['matrix_row'] = chosen.Sample_ID.map({v:i for i,v in enumerate(ids)})
    chosen['is_control'] = chosen.Sample_ID.isin(d.loc[is_control, 'Sample_ID'])
    chosen['pool_key'] = chosen[['Cell_Line','Pert_Time','Machine','Drug_Type']].astype(str).agg('|'.join,axis=1)
    pools = {key: g for key,g in chosen[chosen.is_control].groupby('pool_key', sort=True)}
    finite = x[np.isfinite(x)]
    raw_stats = {'finite_values': int(len(finite)), 'missing_values': int(np.isnan(x).sum()),
                 'nonpositive_values': int((finite<=0).sum()), 'min': float(finite.min()),
                 'max': float(finite.max()), 'quantiles': np.quantile(finite,[0,.01,.5,.99,1]).tolist()}
    del finite
    (out/'raw_extraction_audit.json').write_text(json.dumps({'raw_value_audit':raw_stats,'parser_audit':parse_audit},indent=2),encoding='utf-8')
    # Zero/nonpositive intensities cannot be logged; no pseudo-count or imputation.
    x[~np.isfinite(x) | (x <= 0)] = np.nan
    np.log2(x, out=x)

    def aggregate(frame):
        values = x[frame.matrix_row.to_numpy()]
        counts = np.isfinite(values).sum(axis=0).astype('uint16')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            mean = np.nanmean(values, axis=0)
        return mean, counts

    controls = {key: aggregate(g) for key,g in pools.items()}
    samples, treated, control, tn, cn = [], [], [], [], []
    keys = ['Cell_Line','Pert_ID1','Pert_Name1','Pert_Does1','Pert_Time','Machine','Drug_Type','pool_key']
    for key,g in chosen[~chosen.is_control].groupby(keys, sort=True, dropna=False):
        cell, drug_id, drug, dose, time, machine, arm, pool = key
        if pool not in pools:
            d.loc[d.Sample_ID.isin(g.Sample_ID), 'exclusion_reason'] = 'no_exact_control_pool'
            continue
        # One matrix column per biological replicate label is required for treatment rows.
        assert g.BioRep.notna().all() and not g.BioRep.duplicated().any(), (key, g.Sample_ID.tolist())
        y, count = aggregate(g)
        ctrl, ccount = controls[pool]
        samples.append({'sample_id': f'PTDS24_{len(samples):04d}', 'cell': cell,
                        'drug': drug, 'drug_id': drug_id, 'dose': dose,
                        'dose_unit': 'source_numeric_unit_not_encoded', 'time_h': time,
                        'control_pool': pool, 'n_replicates': len(g),
                        'n_control_measurements': len(pools[pool]), 'batch': 'unreported',
                        'machine': machine, 'drug_type': arm,
                        'treated_sample_ids': ';'.join(g.Sample_ID),
                        'treated_biorep_labels': ';'.join(g.BioRep.astype(str)),
                        'control_sample_ids': ';'.join(pools[pool].Sample_ID),
                        'control_definition': 'time_matched_no_drug_not_0h'})
        treated.append(y); control.append(ctrl); tn.append(count); cn.append(ccount)
    samples = pd.DataFrame(samples)
    treated, control, tn, cn = map(np.stack, [treated, control, tn, cn])
    np.savez_compressed(out/'arrays.npz', treated=treated, control=control,
                        treated_observed=np.isfinite(treated), control_observed=np.isfinite(control),
                        treated_n_observed=tn, control_n_observed=cn,
                        feature_ids=features.feature_id.astype(str).to_numpy(dtype=str))
    samples.to_csv(out/'samples.csv', index=False)
    features.to_csv(out/'features.csv', index=False)
    chosen.to_csv(out/'selected_raw_samples.csv', index=False)
    d[d.exclusion_reason.ne('')].to_csv(out/'excluded_samples.csv', index=False)
    finalize_existing(out)


def finalize_existing(out):
    """Finalize metadata without repeating the expensive source matrix scan."""
    meta_path = ROOT/'baseline/proteintalks/01_sample_info.xlsx'
    matrix_path = ROOT/'baseline/proteintalks/02_protein_intensity_matrix.xlsx'
    samples = pd.read_csv(out/'samples.csv')
    features = pd.read_csv(out/'features.csv',keep_default_na=False)
    chosen = pd.read_csv(out/'selected_raw_samples.csv')
    excluded = pd.read_csv(out/'excluded_samples.csv')
    audit = json.loads((out/'raw_extraction_audit.json').read_text(encoding='utf-8'))
    raw_stats, parse_audit = audit['raw_value_audit'], audit['parser_audit']
    if 'uniprot_id' not in features:
        features = features.rename(columns={'feature_id':'uniprot_id'})
    features['source_row'] = np.arange(2,len(features)+2)
    features['feature_id'] = features.source_row.astype(str)+'|'+features.uniprot_id.astype(str)
    features['feature_row_id'] = ['PTDS_protein_row_'+str(i) for i in features.source_row]
    assert features.feature_id.is_unique
    with np.load(out/'arrays.npz',allow_pickle=False) as archive:
        arrays = {k:archive[k] for k in archive.files}
    arrays['feature_ids'] = features.feature_id.to_numpy(dtype=str)
    treated, control = arrays['treated'], arrays['control']
    assert treated.shape == control.shape == (len(samples),len(features))
    for role in ['treated','control']:
        assert np.array_equal(arrays[role+'_observed'],np.isfinite(arrays[role]))
        assert np.array_equal(arrays[role+'_n_observed']>0,arrays[role+'_observed'])
    temp = out/'arrays.finalizing.npz'
    np.savez_compressed(temp,**arrays)
    temp.replace(out/'arrays.npz')
    features.to_csv(out/'features.csv',index=False)
    drug_features = author_drug_features(out,samples,features.uniprot_id.astype(str).to_numpy())
    (out/'drug_feature_audit.json').write_text(json.dumps(drug_features,indent=2),encoding='utf-8')
    summary = {'task': 'control_protein_plus_perturbation_to_treated_protein',
               'source_files': {str(p.relative_to(ROOT)): {'sha256': sha256(p), 'bytes': p.stat().st_size} for p in [meta_path,matrix_path]},
               'n_conditions': len(samples), 'n_features': len(features), 'n_cells': samples.cell.nunique(),
               'n_drugs': samples.drug_id.nunique(), 'n_control_pools_used': samples.control_pool.nunique(),
               'n_raw_treated': int(samples.n_replicates.sum()), 'n_raw_controls_selected': int(chosen.is_control.sum()),
               'n_raw_control_measurements_used': len({v for ids in samples.control_sample_ids for v in ids.split(';')}),
               'n_raw_samples_selected': len(chosen), 'raw_value_audit': raw_stats, 'parser_audit': parse_audit,
               'exclusion_counts': excluded.exclusion_reason.value_counts().to_dict(),
               'complete_in_control_and_treated_features': int((np.isfinite(treated).all(axis=0)&np.isfinite(control).all(axis=0)).sum()),
               'raw_duplicate_accession_rows_retained': int(features.uniprot_id.duplicated().sum()),
               'feature_identity': 'Source Excel row number|original UniProt ID; original accession in features.csv uniprot_id. No duplicate rows collapsed.',
               'transformation': 'Positive source intensities -> log2 per measurement -> unweighted mean of available biological replicates. No sample normalization, imputation, feature filtering or model fitting.',
               'intensity_units': 'Source protein intensity; upstream processing not inferred from filename. No absolute concentration claim.',
               'dose_units': 'Numeric Pert_Does1 retained; unit absent in supplied sample table, so not asserted from this file.',
               'control_matching': 'Exact Cell_Line + Pert_Time(24 h) + Machine + Drug_Type. Machine is instrument, not biological batch. All no-drug arms require absent second drug. Control BioRep labels missing, so controls counted as measurements.',
               'missingness': {'treated_fraction': float(np.isnan(treated).mean()), 'control_fraction': float(np.isnan(control).mean()), 'zero_or_negative_treated_as_missing': True},
               'true_0h': False, 'cell_aliases_merged': False, 'drug_features': drug_features,
               'limitations': ['24 h no-drug controls are contextual baselines, not pre-treatment longitudinal observations.', 'Solvent and biological batch are not established by supplied metadata.', 'MDA-MB-453 and MDA-MB-453(ATCC) retained separately.', 'Author expr and synthetic 0 h rows excluded.']}
    (out/'prep_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ['n_conditions','n_features','n_cells','n_drugs','n_control_pools_used','missingness']},indent=2),flush=True)


if __name__ == '__main__':
    main()
