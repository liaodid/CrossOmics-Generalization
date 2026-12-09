"""Prepare actual RNA abundances for a control + perturbation -> treated baseline.

No model fitting or feature selection. Run from any directory with Python, numpy,
h5py and scipy; the project's tmp/rna24_deps is a supported dependency location.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tmp/rna24_deps'))
import h5py
import numpy as np
from scipy.sparse import csr_matrix


def decode(value):
    if isinstance(value, bytes):
        return value.decode('utf-8')
    if isinstance(value, np.generic):
        return decode(value.item())
    if isinstance(value, np.ndarray):
        return [decode(x) for x in value]
    return value


def read_h5(node):
    if isinstance(node, h5py.Dataset):
        return decode(node[()])
    if 'categories' in node and 'codes' in node:
        cats = read_h5(node['categories'])
        return [cats[int(c)] if c >= 0 else None for c in node['codes'][()]]
    return {k: read_h5(v) for k, v in node.items()}


def write_csv(path, rows, fields=None):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def prepare_sciplex(args):
    source = ROOT / 'data/sciplex3/processed/mcf7_24h_human/expression_human.h5ad'
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    complete = json.loads((source.parent / 'COMPLETE_human.json').read_text(encoding='utf-8-sig'))
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    assert complete['complete'] and digest == complete['files'][source.name]
    with h5py.File(source) as f:
        obs, var, uns = (read_h5(f[k]) for k in ('obs', 'var', 'uns'))
        x = f['X']
        counts = csr_matrix((x['data'][()], x['indices'][()], x['indptr'][()]), shape=tuple(x.attrs['shape']))
    assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
    rows = [dict(zip(obs, v)) for v in zip(*obs.values())]
    assert len(set(r['Combo'] for r in rows)) == len(rows), 'Duplicate source wells'
    assert np.array_equal(np.asarray(counts.sum(axis=1)).ravel(), obs['total_umi'])
    keys = lambda r: (r['cell_line'], r['plate'], r['replicate'], r['time_h'])
    controls, groups = defaultdict(list), defaultdict(list)
    excluded = []
    for i, r in enumerate(rows):
        if r['n_cells'] < args.min_cells:
            excluded.append({**r, 'reason': 'n_cells_below_threshold'})
        elif r['is_control']:
            assert r['control_type'] == 'vehicle' and r['dose_uM'] == 0
            controls[keys(r)].append(i)
        else:
            groups[keys(r) + (r['rna_drug'].strip(), r['dose_uM'])].append(i)
    structure_source = ROOT / 'reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv'
    with structure_source.open(encoding='utf-8-sig', newline='') as stream:
        structures = defaultdict(list)
        for r in csv.DictReader(stream):
            structures[r['drug'].strip().casefold()].append(r)
    def norm(indices):
        vec = np.asarray(counts[indices].sum(axis=0)).ravel().astype(np.float64)
        assert vec.sum() > 0
        return np.log1p(vec * (1e4 / vec.sum())).astype(np.float32)
    control_norm = {k: norm(v) for k, v in controls.items()}
    samples, ca, ta, drugs = [], [], [], {}
    for key, idx in sorted(groups.items()):
        r = rows[idx[0]]
        ci = controls.get(key[:4], [])
        if not ci:
            excluded.extend({**rows[i], 'reason': 'no_same_plate_replicate_time_vehicle'} for i in idx)
            continue
        chemicals = structures.get(key[4].casefold(), [])
        chem = chemicals[0] if len({c['canonical_smiles'] for c in chemicals}) == 1 else {}
        samples.append({
            'sample_id': f'sciplex3_condition_{len(samples):04d}', 'cell': r['cell_line'],
            'drug': key[4], 'dose': r['dose_uM'], 'dose_unit': 'uM', 'time_h': r['time_h'],
            'control_pool': '|'.join(map(str, key[:4])) + '|Vehicle',
            'n_replicates': len(idx), 'n_cells': sum(rows[i]['n_cells'] for i in idx),
            'batch': r['plate'], 'replicate': r['replicate'],
            'source_samples': ';'.join(rows[i]['rna_id'] for i in idx),
            'source_wells': ';'.join(rows[i]['Combo'] for i in idx),
            'control_source_samples': ';'.join(rows[i]['rna_id'] for i in ci),
            'control_n_cells': sum(rows[i]['n_cells'] for i in ci),
            'control_n_replicates': len(ci), 'control_time_h': r['time_h'],
            'qval_pass_fraction_min': min(rows[i]['qval_pass_fraction'] for i in idx),
            'human_umi_fraction_min': min(rows[i]['human_umi_fraction'] for i in idx),
            'canonical_smiles': chem.get('canonical_smiles', ''),
            'parent_inchikey': chem.get('parent_inchikey', ''), 'pubchem_cid': chem.get('pubchem_cid', ''),
        })
        drugs[key[4]] = {'drug': key[4], 'canonical_smiles': chem.get('canonical_smiles', ''),
                       'parent_inchikey': chem.get('parent_inchikey', ''), 'pubchem_cid': chem.get('pubchem_cid', ''),
                       'match_basis': 'exact_case_whitespace_name' if chem else 'unavailable', 'structure_source': str(structure_source)}
        ca.append(control_norm[key[:4]])
        ta.append(norm(idx))
    ca, ta = np.stack(ca), np.stack(ta)
    ids = np.asarray(var['gene_id'], dtype=str)
    assert len(set(ids)) == len(ids) and all(g.startswith('ENSG') for g in ids)
    np.savez_compressed(out / 'arrays.npz', control=ca, treated=ta, feature_ids=ids,
                        control_observed_mask=np.ones(ca.shape, dtype=bool), treated_observed_mask=np.ones(ta.shape, dtype=bool),
                        control_missing_mask=np.zeros(ca.shape, dtype=bool), treated_missing_mask=np.zeros(ta.shape, dtype=bool))
    write_csv(out / 'samples.csv', samples)
    write_csv(out / 'features.csv', [{'feature_id': ids[i], **{k:v[i] for k,v in var.items()}} for i in range(len(ids))])
    write_csv(out / 'excluded_samples.csv', excluded, list(rows[0]) + ['reason'])
    write_csv(out / 'drug_structures.csv', list(drugs.values()))
    summary = {
        'dataset': 'sci-Plex3 GSM4150378 MCF7 human genes', 'source': str(source), 'source_sha256': digest,
        'source_shape': list(counts.shape), 'source_uns': uns, 'source_manifest': complete,
        'n_samples': len(samples), 'n_features': len(ids), 'n_drugs': len(drugs),
        'n_control_pools': len(controls), 'n_source_controls_retained': sum(map(len, controls.values())),
        'n_excluded_source_samples': len(excluded), 'min_cells_per_source_sample': args.min_cells,
        'n_drugs_with_structure': sum(bool(d['canonical_smiles']) for d in drugs.values()),
        'cells': ['MCF7'], 'times_h': [24], 'doses_uM': sorted(set(s['dose'] for s in samples)),
        'normalization': 'Sum raw UMI across same cell+plate+replicate+time+drug+dose wells, then log1p(10000*counts/library_sum). Vehicle controls pooled within cell+plate+replicate+time.',
        'replicates_definition': 'n_replicates counts source wells in each output; biological replicate label retained separately and not collapsed across plates.',
        'missingness': 'All measured human features retained, including versioned and PAR_Y genes. Sparse zeros are observed count zeros; observed and missing masks explicit.',
        'split_requirements': 'Group all doses, wells and replicate labels by drug for unseen-drug split. Training-only feature selection/scaling. Same-plate vehicle is an available inference covariate. No treated held-out data in preprocessing.',
        'limitations': ['MCF7 only; 24h vehicle is not measured 0h initial RNA.',
                       'Source single-cell filtering was disabled; qval flags retained and reported, minimum well n_cells=30 applied here.',
                       'Plate, drug and dose layout may confound prediction; retain plate and replicate labels for sensitivity analysis.',
                       'Only exact case/whitespace chemical-name matches to local Tahoe structure map are populated; missing structures are not guessed.',
                       'Independent cohort; no merging or normalization with Tahoe.'],
    }
    (out / 'prep_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ('n_samples','n_features','n_drugs','n_control_pools','n_excluded_source_samples','n_drugs_with_structure')}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=ROOT / 'data/tahoe-100m/processed/ptds-alignment/pseudobulk_raw_counts.h5ad')
    parser.add_argument('--out', type=Path, default=ROOT / 'data/perturbation-baselines-2026-11-20/task1')
    parser.add_argument('--min-cells', type=int, default=30)
    parser.add_argument('--dataset', choices=['tahoe', 'sciplex3'], default='tahoe')
    args = parser.parse_args()
    if args.dataset == 'sciplex3':
        if args.out == parser.get_default('out'):
            args.out = ROOT / 'data/perturbation-baselines-2026-11-20/task1_sciplex3'
        prepare_sciplex(args)
        return
    args.out.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.source, 'r') as f:
        obs, var, uns = (read_h5(f[k]) for k in ('obs', 'var', 'uns'))
        x = f['X']
        counts = csr_matrix((x['data'][()], x['indices'][()], x['indptr'][()]), shape=tuple(x.attrs['shape'])).toarray().astype(np.float64)
    assert uns['extraction']['complete'], 'Refuse incomplete extraction'
    assert np.isfinite(counts).all() and (counts >= 0).all()
    assert len(set(obs['pseudobulk_id'])) == len(counts)
    assert len(set(zip(obs['sample'], obs['cell_line_id'], obs['plate']))) == len(counts), 'Repeated source sample may double-count cells'
    feature_ids = np.asarray(var['ensembl_id'], dtype=str)
    assert len(feature_ids) == counts.shape[1] and len(set(feature_ids)) == len(feature_ids)
    source_obs = [dict(zip(obs, values)) for values in zip(*obs.values())]
    excluded, usable = [], []
    for i, row in enumerate(source_obs):
        if row['n_cells'] < args.min_cells or counts[i].sum() <= 0:
            excluded.append({**row, 'reason': 'n_cells_below_threshold' if row['n_cells'] < args.min_cells else 'zero_library'})
        else:
            usable.append(i)
    controls, treated = defaultdict(list), defaultdict(list)
    for i in usable:
        row = source_obs[i]
        batch = (row['cell_line_id'], row['plate'], row['time_h_from_paper'])
        if row['alignment_role'] == 'plate_control':
            assert row['drug'] == 'DMSO_TF' and row['dose'] == 0
            controls[batch].append(i)
        else:
            assert row['alignment_role'] == 'matched_drug'
            treated[batch + (row['drug'], row['dose'], row['dose_unit'])].append(i)
    structure_source = ROOT / 'reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv'
    with structure_source.open(encoding='utf-8-sig', newline='') as stream:
        structures = defaultdict(list)
        for row in csv.DictReader(stream):
            structures[row['drug']].append(row)
    def lognorm(indices):
        vector = counts[indices].sum(axis=0)
        return np.log1p(1e4 * vector / vector.sum()).astype(np.float32)
    samples, control_array, treated_array, drug_records = [], [], [], {}
    for key, indices in sorted(treated.items()):
        cidx = controls.get(key[:3], [])
        if not cidx:
            excluded.extend({**source_obs[i], 'reason': 'no_same_cell_plate_time_DMSO'} for i in indices)
            continue
        row = source_obs[indices[0]]
        chemical = structures.get(row['drug'], [])
        unique_chem = {(c['canonical_smiles'], c['parent_inchikey'], c['pubchem_cid']) for c in chemical}
        assert len(unique_chem) <= 1, f"Ambiguous chemical structure for {row['drug']}"
        chem = chemical[0] if chemical else {}
        pool = '|'.join(str(v) for v in key[:3]) + '|DMSO_TF'
        samples.append({
            'sample_id': f'tahoe_condition_{len(samples):04d}', 'cell': row['cell_name'],
            'cell_line_id': row['cell_line_id'], 'drug': row['drug'], 'dose': row['dose'],
            'dose_unit': row['dose_unit'], 'time_h': row['time_h_from_paper'],
            'control_pool': pool, 'n_replicates': len(indices),
            'n_cells': sum(source_obs[i]['n_cells'] for i in indices), 'batch': row['plate'],
            'source_samples': ';'.join(source_obs[i]['sample'] for i in indices),
            'source_pseudobulk_ids': ';'.join(source_obs[i]['pseudobulk_id'] for i in indices),
            'control_source_samples': ';'.join(source_obs[i]['sample'] for i in cidx),
            'control_pseudobulk_ids': ';'.join(source_obs[i]['pseudobulk_id'] for i in cidx),
            'control_n_cells': sum(source_obs[i]['n_cells'] for i in cidx),
            'control_n_replicates': len(cidx), 'control_time_h': key[2],
            'canonical_smiles': chem.get('canonical_smiles', ''),
            'parent_inchikey': chem.get('parent_inchikey', ''),
            'pubchem_cid': chem.get('pubchem_cid', ''),
        })
        drug_records[row['drug']] = {
            'drug': row['drug'], 'canonical_smiles': chem.get('canonical_smiles', ''),
            'parent_inchikey': chem.get('parent_inchikey', ''), 'pubchem_cid': chem.get('pubchem_cid', ''),
            'match_basis': 'exact_source_drug_name' if chemical else 'unavailable',
            'structure_source': str(structure_source),
        }
        control_array.append(lognorm(cidx))
        treated_array.append(lognorm(indices))
    control_array, treated_array = np.stack(control_array), np.stack(treated_array)
    assert np.isfinite(control_array).all() and np.isfinite(treated_array).all()
    np.savez_compressed(args.out / 'arrays.npz', control=control_array, treated=treated_array,
                        feature_ids=feature_ids, control_observed_mask=np.ones_like(control_array, dtype=bool),
                        treated_observed_mask=np.ones_like(treated_array, dtype=bool),
                        control_missing_mask=np.zeros_like(control_array, dtype=bool),
                        treated_missing_mask=np.zeros_like(treated_array, dtype=bool))
    write_csv(args.out / 'samples.csv', samples)
    write_csv(args.out / 'features.csv', [{'feature_id': feature_ids[i], **{k: v[i] for k, v in var.items()}} for i in range(len(feature_ids))])
    write_csv(args.out / 'excluded_samples.csv', excluded, list(source_obs[0]) + ['reason'])
    write_csv(args.out / 'drug_structures.csv', list(drug_records.values()))
    summary = {
        'task': 'control_RNA_plus_perturbation_to_24h_treated_RNA',
        'source': str(args.source.resolve()), 'source_sha256': hashlib.sha256(args.source.read_bytes()).hexdigest(),
        'source_extraction': uns['extraction'], 'source_shape': list(counts.shape),
        'source_total_cells': sum(obs['n_cells']), 'min_cells_per_source_sample': args.min_cells,
        'n_samples': len(samples), 'n_features': len(feature_ids), 'n_drugs': len(drug_records),
        'n_cells_lines': len(set(s['cell'] for s in samples)), 'cells': sorted(set(s['cell'] for s in samples)),
        'times_h': sorted(set(s['time_h'] for s in samples)), 'doses_uM': sorted(set(s['dose'] for s in samples)),
        'n_control_pools': len(set(s['control_pool'] for s in samples)),
        'n_source_treated_retained': sum(s['n_replicates'] for s in samples),
        'n_source_controls_retained': sum(len(indices) for indices in controls.values()),
        'n_excluded_source_samples': len(excluded),
        'n_drugs_with_structure': sum(bool(d['canonical_smiles']) for d in drug_records.values()),
        'normalization': 'Sum raw UMI across retained source wells of exact cell+plate+time+drug+dose+unit condition, then log1p(10000*counts/library_sum). Pool DMSO by cell+plate+time identically.',
        'replicates_definition': 'Distinct sample IDs/wells, not cells or extraction shards; independent biological replicate status is not established.',
        'missingness': 'All genes in source assay retained; sparse entries are observed zero counts, not missing. Explicit observed and missing masks supplied.',
        'split_requirements': 'Group by drug across every dose and plate; do all feature selection/scaling on training folds only. Same-plate DMSO is an available inference covariate; never use treated held-out rows in preprocessing. Consider plate-confounding sensitivity.',
        'limitations': [
            'One cell line (HS-578T), one endpoint (24h); cannot estimate cell-line or time generalization.',
            'DMSO is a time-matched 24h control, not a measured 0h initial state.',
            'Small PTDS-matched subset of Tahoe, not a random or comprehensive perturbation panel.',
            'Dose and plate are strongly associated; compound groups and plate sensitivity should be reported.',
            'Source README notes 3308 local shard numbers vs 3312 completed candidate shards; H5 extraction complete=true and upstream summary validation_passed=true. This run uses the consolidated H5 and does not re-audit source shard completeness.',
            'Chemical strings are copied verbatim from local source map, exact drug-name match; stereochemical completeness has not been newly validated.',
        ],
    }
    (args.out / 'prep_summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps({k: summary[k] for k in ('n_samples','n_features','n_drugs','n_control_pools','n_excluded_source_samples','n_drugs_with_structure')}, indent=2))


if __name__ == '__main__':
    main()
