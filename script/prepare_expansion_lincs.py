"""Prepare separate LINCS-I/II Level-3 baseline cohorts from verified subsets.

No training, log transform, count normalization, cross-source pooling, or assumed
culture-plate equivalence. Unique explicit vehicle on the matched plate is an
inferred assignment, not a verified treatment-level solvent annotation.
"""
from pathlib import Path
import argparse
import gc
import hashlib
import json
import shutil
import sys
import time
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT / 'tmp/rna24_deps'))
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*')

DATA = ROOT / 'data/perturbation-expansion-2026-11-22'
SPECS = {
    'i': dict(label='LINCS-I', geo='GSE92742', prefix='lincs1',
        folder_id='1QD5fpecWeA9ZMOb89AaFJOwVdeRbucxK',
        matrix_id='1_3TDwTIXvSzlaIAxcK7FkCcb8geVdDOt',
        genes_id='1lODj3u4bxMwEj1KRlvmDmTzxlL6uArII',
        audit='task1_lincs_i_treated_audit.csv', plate_basis='rna_plate',
        expected_samples=75234, expected_controls=3498),
    'ii': dict(label='LINCS-II', geo='GSE70138', prefix='lincs2',
        folder_id='1_AiTycu_QWD94Zuk8nFXAkEZum77RMRg',
        matrix_id='18EA_Tt9WoL5vVjiUuo_El-lTeiJyXG1Z',
        genes_id='1Nzb4H2xSHy425jAytcsk_TF8K4YSx5MZ',
        audit='task1_lincs_ii_treated_audit.csv', plate_basis='det_plate',
        expected_samples=54173, expected_controls=3198),
}


def sha256(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')


def structure_map(required):
    """Match the previous audit's largest-fragment/full-InChIKey policy."""
    paths = [ROOT / 'results/unipert-g2cp_ptds/results/cmap_compound_structure_map.csv',
             ROOT / 'reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv']
    smiles = set()
    for p in paths:
        d = pd.read_csv(p, keep_default_na=False, usecols=['canonical_smiles'])
        smiles.update(d.canonical_smiles[d.canonical_smiles.ne('')])
    result = {}
    for text in sorted(smiles):
        try:
            mol = Chem.MolFromSmiles(text)
            if mol is None: continue
            mol = max(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True), key=lambda m: m.GetNumHeavyAtoms())
            key = Chem.MolToInchiKey(mol)
            if key in required:
                canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
                if key not in result or canonical < result[key]: result[key] = canonical
        except Exception:
            continue
    missing = required - result.keys()
    if missing: raise ValueError(f'No verified structure for audited chemical IDs: {sorted(missing)}')
    return result, paths


class DiskCSR:
    """Read scipy NPZ arrays as mmap; only reconstruct one row or mean at a time."""
    def __init__(self, path, dest):
        dest.mkdir(exist_ok=True)
        marker = dest / 'source.json'
        stamp = dict(bytes=path.stat().st_size, sha256=sha256(path))
        valid = marker.exists() and json.loads(marker.read_text()) == stamp
        with zipfile.ZipFile(path) as z:
            expected = {'data.npy', 'indices.npy', 'indptr.npy', 'shape.npy', 'format.npy'}
            assert set(z.namelist()) == expected
            for name in sorted(expected):
                target = dest / name
                if not valid or not target.exists() or target.stat().st_size != z.getinfo(name).file_size:
                    with z.open(name) as src, target.open('wb') as out:
                        shutil.copyfileobj(src, out, 1024 * 1024)
        write_json(marker, stamp)
        assert np.load(dest / 'format.npy', allow_pickle=False).item() == b'csr'
        self.shape = tuple(np.load(dest / 'shape.npy', allow_pickle=False).tolist())
        self.values = np.load(dest / 'data.npy', mmap_mode='r', allow_pickle=False)
        self.indices = np.load(dest / 'indices.npy', mmap_mode='r', allow_pickle=False)
        self.ptr = np.load(dest / 'indptr.npy', mmap_mode='r', allow_pickle=False)
        assert len(self.ptr) == self.shape[0] + 1 and self.ptr[-1] == len(self.values) == len(self.indices)
        assert np.diff(self.ptr).min() >= 0 and np.diff(self.ptr).max() <= self.shape[1]
        low, high = float('inf'), -float('inf')
        for start in range(0, len(self.values), 1_000_000):
            block = self.values[start:start+1_000_000]
            assert np.isfinite(block).all(), 'nonfinite source matrix'
            low, high = min(low, float(block.min())), max(high, float(block.max()))
        self.qc = dict(shape=list(self.shape), all_stored_values_finite=True,
                       stored_min=low, stored_max=high, implicit_zeros=int(np.prod(self.shape)-len(self.values)),
                       all_zero_rows=int((np.diff(self.ptr) == 0).sum()))

    def row(self, row):
        a, b = int(self.ptr[row]), int(self.ptr[row+1])
        ix = self.indices[a:b]
        assert len(ix) == len(np.unique(ix)) and ((ix >= 0) & (ix < self.shape[1])).all()
        vector = np.zeros(self.shape[1], dtype=np.float64)
        vector[ix] = self.values[a:b]
        return vector

    def mean(self, rows):
        assert len(rows)
        total = np.zeros(self.shape[1], dtype=np.float64)
        for row in rows: total += self.row(row)
        return (total / len(rows)).astype(np.float32)


def prepare(phase):
    started = time.perf_counter()
    spec = SPECS[phase]
    out = DATA / ('task1_lincs_' + phase)
    raw = out / 'source'
    raw.mkdir(parents=True, exist_ok=True)
    evidence = ROOT / 'reports/drive-run-audit-20261113'
    for name in ['samples.csv', 'COMPLETE.json']:
        shutil.copy2(evidence / (spec['prefix'] + '__' + name), raw / name)
    complete = json.loads((raw / 'COMPLETE.json').read_text())
    assert complete['complete'] and complete['n_genes'] == 978
    source_hashes = {}
    for name in ['expression.npz', 'genes.csv', 'samples.csv']:
        p = raw / name
        actual = sha256(p)
        assert actual == complete['files'][name], (phase, name, actual)
        source_hashes[str(p.relative_to(ROOT))] = dict(bytes=p.stat().st_size, sha256=actual)
    write_json(raw / 'download_provenance.json', dict(provider='Google Drive connected authenticated raw fetch',
        folder_url='https://drive.google.com/drive/folders/' + spec['folder_id'],
        expression_file_url='https://drive.google.com/file/d/' + spec['matrix_id'] + '/view',
        genes_file_url='https://drive.google.com/file/d/' + spec['genes_id'] + '/view',
        download_date='2026-11-22', original_complete_manifest_hashes_verified=True,
        local_search_scope=['D:/research/杭医所', 'C:/Users/iamlc/Downloads'],
        original_full_GCTX_downloaded=False))
    obs = pd.read_csv(raw / 'samples.csv', keep_default_na=False)
    obs['matrix_row'] = np.arange(len(obs))
    assert obs.rna_id.is_unique and obs.inst_id.is_unique and obs.gctx_column_index.is_monotonic_increasing
    obs['is_control'] = obs.is_control.astype(str).str.lower().eq('true')
    assert len(obs) == spec['expected_samples'] and int(obs.is_control.sum()) == spec['expected_controls']
    assert obs.time_h.eq(24).all() and obs.pert_time_unit.str.lower().eq('h').all()
    assert obs.plate.eq(obs[spec['plate_basis']]).all()
    audit_path = ROOT / 'reports/data-expansion-audit-2026-11-22' / spec['audit']
    audit = pd.read_csv(audit_path, usecols=['rna_id', 'chemical_id', 'chemical_method'], keep_default_na=False)
    assert audit.rna_id.is_unique and set(audit.rna_id) == set(obs.loc[~obs.is_control, 'rna_id'])
    source_hashes[str(audit_path.relative_to(ROOT))] = dict(bytes=audit_path.stat().st_size, sha256=sha256(audit_path))
    tr = obs[~obs.is_control].merge(audit, on='rna_id', validate='1:1')
    assert tr.pert_type.eq('trt_cp').all()
    tr['dose'] = pd.to_numeric(tr.dose_uM, errors='coerce')
    tr['cell'] = tr.cell_key
    tr['batch'] = tr.plate
    tr['exclusion_reason'] = ''
    tr.loc[tr.chemical_id.eq(''), 'exclusion_reason'] = 'unresolved_or_ambiguous_chemical_structure'
    tr.loc[tr.dose.isna() | tr.dose.le(0) | ~tr.pert_dose_unit.str.lower().eq('um'), 'exclusion_reason'] = 'invalid_positive_uM_dose'

    # Never use untreated rows as vehicle, or join different vehicle labels.
    vehicle = obs[obs.is_control & obs.pert_type.eq('ctl_vehicle')].copy()
    assert set(vehicle.rna_drug) <= {'DMSO', 'H2O'}
    keys = ['cell_key', 'plate', 'time_h']
    vehicle_labels = vehicle.groupby(keys).rna_drug.agg(lambda s: sorted(set(s)))
    pools = []
    assignment = {}
    for key, labels in vehicle_labels.items():
        if len(labels) != 1: continue
        cell, plate, t = key
        solvent = labels[0]
        rows = vehicle[vehicle.cell_key.eq(cell) & vehicle.plate.eq(plate) & vehicle.time_h.eq(t) & vehicle.rna_drug.eq(solvent)]
        pool_id = f'{spec["geo"]}|{cell}|{plate}|{t}|{solvent}'
        assignment[key] = (pool_id, solvent)
        pools.append(dict(control_pool=pool_id, cell=cell, batch=plate, time_h=t, solvent=solvent,
            n_control_instances=len(rows), source_samples=';'.join(rows.rna_id), matrix_rows=rows.matrix_row.tolist()))
    tr['control_pool'] = [assignment.get((r.cell_key, r.plate, r.time_h), ('', ''))[0] for r in tr.itertuples()]
    tr['solvent'] = [assignment.get((r.cell_key, r.plate, r.time_h), ('', ''))[1] for r in tr.itertuples()]
    tr.loc[tr.control_pool.eq(''), 'exclusion_reason'] = 'no_single_explicit_vehicle_on_matched_cell_plate_time'
    excluded = tr[tr.exclusion_reason.ne('')]
    excluded.to_csv(out / 'excluded_samples.csv', index=False)
    tr = tr[tr.exclusion_reason.eq('')].copy()
    assert len(tr) and tr.control_pool.ne('').all()
    required = set(tr.chemical_id)
    smiles, structure_paths = structure_map(required)
    for p in structure_paths: source_hashes[str(p.relative_to(ROOT))] = dict(bytes=p.stat().st_size, sha256=sha256(p))
    representative = tr.groupby('chemical_id').rna_drug.agg(lambda s: sorted(set(s), key=lambda x: (len(x), x.casefold()))[0]).to_dict()
    counts = pd.Series(list(representative.values())).value_counts()
    names = {key: (name if counts[name] == 1 else f'{name} [{key}]') for key, name in representative.items()}
    assert len(set(names.values())) == len(names)
    fingerprint = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    chemicals = sorted(required)
    fingerprints = np.stack([fingerprint.GetFingerprintAsNumPy(Chem.MolFromSmiles(smiles[key])) for key in chemicals]).astype(np.float32)
    assert fingerprints.shape == (len(chemicals), 1024) and np.isfinite(fingerprints).all()
    np.savez_compressed(out / 'drug_features.npz', drug_names=np.array([names[k] for k in chemicals]),
        chemical_ids=np.array(chemicals), features=fingerprints)
    label_groups = tr.groupby('chemical_id').agg(
        source_drug_labels=('rna_drug', lambda s: ';'.join(sorted(set(s)))),
        source_pert_ids=('pert_id', lambda s: ';'.join(sorted(set(s)))))
    drugs = pd.DataFrame([dict(drug=names[k], chemical_id=k, canonical_smiles=smiles[k],
        source_drug_labels=label_groups.at[k, 'source_drug_labels'],
        source_pert_ids=label_groups.at[k, 'source_pert_ids'],
        fingerprint='RDKit Morgan radius2 1024bits largest_fragment') for k in chemicals])
    drugs.to_csv(out / 'drugs.csv', index=False)
    feature = pd.read_csv(raw / 'genes.csv', dtype={'gene_id': str})
    assert len(feature) == 978 and feature.gene_id.is_unique and feature.pr_is_lm.eq(1).all()
    feature.insert(0, 'feature_id', feature.gene_id)
    feature['model_eligible'] = True
    feature.to_csv(out / 'features.csv', index=False)
    feature_ids = feature.feature_id.to_numpy(dtype=str)
    source = DiskCSR(raw / 'expression.npz', raw / 'csr_cache')
    assert source.shape == (len(obs), len(feature))
    assert source.qc['all_zero_rows'] == 0
    pool_frame = pd.DataFrame(pools)
    pool_rows = dict(zip(pool_frame.control_pool, pool_frame.matrix_rows))
    pool_values = {key: source.mean(rows) for key, rows in pool_rows.items()}
    pool_frame.drop(columns='matrix_rows').to_csv(out / 'control_pools.csv', index=False)
    pool_frame[['control_pool', 'matrix_rows']].to_json(out / 'control_matrix_rows.json', orient='records')
    grouping = ['cell', 'chemical_id', 'dose', 'time_h', 'batch', 'solvent', 'control_pool']
    grouped = tr.groupby(grouping, sort=True, dropna=False)
    n_groups = grouped.ngroups
    cache = out / 'ridge_cache'
    cache.mkdir(exist_ok=True)
    control = np.lib.format.open_memmap(cache / 'control.npy', mode='w+', dtype=np.float32, shape=(n_groups, 978))
    treated = np.lib.format.open_memmap(cache / 'treated.npy', mode='w+', dtype=np.float32, shape=(n_groups, 978))
    records, grouping_rows = [], []
    print(f'{spec["label"]}: aggregating {len(tr)} treated instances into {n_groups} conditions', flush=True)
    for i, (key, rows) in enumerate(grouped):
        cell, chemical_id, dose, t, batch, solvent, pool = key
        matrix_rows = rows.matrix_row.tolist()
        treated[i] = source.mean(matrix_rows)
        control[i] = pool_values[pool]
        records.append(dict(sample_id=f'{spec["geo"]}_condition_{i:06d}', cell=cell, drug=names[chemical_id],
            chemical_id=chemical_id, dose=dose, dose_unit='uM', time_h=t, control_pool=pool,
            n_replicates=len(rows), batch=batch, solvent=solvent,
            solvent_assignment_source='unique_vehicle_on_matched_plate_inferred',
            plate_basis=spec['plate_basis'], n_control_replicates=len(pool_rows[pool]),
            source_samples=';'.join(rows.rna_id), source_pert_ids=';'.join(sorted(set(rows.pert_id))),
            source_drug_labels=';'.join(sorted(set(rows.rna_drug))), source=spec['geo'],
            replicate_count_basis='source_instance_count_not_verified_biological_replicates'))
        grouping_rows.append(dict(sample_id=records[-1]['sample_id'], matrix_rows=matrix_rows))
    control.flush(); treated.flush()
    samples = pd.DataFrame(records)
    samples.to_csv(out / 'samples.csv', index=False)
    pd.DataFrame(grouping_rows).to_json(out / 'treated_matrix_rows.json', orient='records')
    np.save(cache / 'feature_ids.npy', feature_ids)
    for start in range(0, len(samples), 2048):
        assert np.isfinite(control[start:start+2048]).all() and np.isfinite(treated[start:start+2048]).all()
    np.savez_compressed(out / 'arrays.npz', control=control, treated=treated, feature_ids=feature_ids)
    stamp = dict(size=(out / 'arrays.npz').stat().st_size, mtime_ns=(out / 'arrays.npz').stat().st_mtime_ns)
    write_json(cache / 'source.json', stamp)

    # Independent deterministic row reconstruction and grouping checks.
    spots = sorted(set(np.linspace(0, len(samples)-1, 21, dtype=int).tolist()))
    for i in spots:
        rows = grouping_rows[i]['matrix_rows']
        expected = np.stack([source.row(row) for row in rows]).mean(axis=0).astype(np.float32)
        np.testing.assert_allclose(treated[i], expected, rtol=0, atol=1e-6)
        crow = pool_rows[samples.iloc[i].control_pool]
        expected_control = np.stack([source.row(row) for row in crow]).mean(axis=0).astype(np.float32)
        np.testing.assert_allclose(control[i], expected_control, rtol=0, atol=1e-6)
    assert samples.n_replicates.sum() == len(tr)
    assert samples.sample_id.is_unique and not samples.duplicated(grouping).any()
    assert set(samples.drug) == set(names.values()) and set(samples.control_pool) <= set(pool_rows)
    assert not (set(tr.rna_id) & set(vehicle.rna_id))
    summary = dict(source=spec['geo'], source_label=spec['label'], date='2026-11-22',
        n_source_samples=len(obs), n_source_treated=int((~obs.is_control).sum()), n_source_controls=int(obs.is_control.sum()),
        n_source_vehicle_controls=len(vehicle), n_excluded_untreated_controls=int((obs.pert_type == 'ctl_untrt').sum()),
        n_treated_instances_used=len(tr), n_excluded_treated=len(excluded),
        excluded_treated_reasons=excluded.exclusion_reason.value_counts().to_dict(),
        n_aggregated_conditions=len(samples), n_cells=int(samples.cell.nunique()), cells=sorted(samples.cell.unique()),
        n_chemical_groups=len(chemicals), n_features=978, n_control_pools=len(pool_frame),
        n_nominal_cell_chemical_dose_time_conditions=len(samples[['cell', 'chemical_id', 'dose', 'time_h']].drop_duplicates()),
        solvents=sorted(samples.solvent.unique()), conditions_by_solvent=samples.solvent.value_counts().to_dict(),
        n_treated_instances_by_solvent=tr.solvent.value_counts().to_dict(),
        raw_matrix_qc=source.qc, all_prepared_values_finite=True,
        scale='original Level 3 normalized expression; unchanged; no log or count/library normalization',
        treatment_aggregation='arithmetic mean within cell+chemical identity+dose+time+plate+solvent',
        control_rule='same source/cell/plate/time; sole explicitly labeled vehicle; exclude untreated; never mix DMSO/H2O',
        solvent_assignment_source='unique_vehicle_on_matched_plate_inferred',
        limitations=['Treatment-level solvent annotation absent; assignment inferred from unique vehicle on exact matched plate.',
            'Repeated source instances do not certify independent biological replicates.',
            'LINCS-I RNA plate and LINCS-II detection plate are kept in separate cohorts.',
            'Detection plate is not proof of culture-batch matching; LINCS-II uses detection-plate protocol only.',
            'Cell backgrounds with multiple conditions are not additional independent cell identities.'],
        actual_drug_feature_type='RDKit Morgan radius2 1024bits, largest fragment; full InChIKey groups',
        preparation_wall_seconds=round(time.perf_counter()-started, 3))
    write_json(out / 'prep_summary.json', summary)
    write_json(out / 'source_hashes.json', source_hashes)
    verification = dict(status='passed', source_complete_hashes_match=True, source_observation_axis_ids_verified=True,
        all_source_stored_values_finite=True, all_prepared_values_finite=True,
        no_untreated_or_mixed_vehicle_controls=True, aggregated_treated_instances_accounted_for=True,
        independent_source_row_spotchecks=len(spots), spotcheck_atol=1e-6,
        true_Morgan1024_verified=True, n_chemical_groups=len(chemicals), training_run=False)
    write_json(out / 'verification.json', verification)
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    del source, control, treated, grouped
    gc.collect()


def fingerprint_split_groups(phase):
    """Keep structural conditions distinct, but assign identical inputs one split."""
    out = DATA / ('task1_lincs_' + phase)
    with np.load(out / 'drug_features.npz', allow_pickle=False) as z:
        names = z['drug_names'].copy()
        values = z['features'].copy()
        inchikeys = z['parent_inchikey'].copy() if 'parent_inchikey' in z else z['chemical_ids'].copy()
    assert values.shape == (len(names), 1024) and set(np.unique(values)) <= {0., 1.}
    split_groups = np.array([hashlib.sha256(row.astype(np.uint8).tobytes()).hexdigest() for row in values])
    assert all(len(key) == 64 for key in split_groups)
    np.savez_compressed(out / 'drug_features.npz', drug_names=names, chemical_ids=split_groups,
        parent_inchikey=inchikeys, features=values)
    name_groups = dict(zip(names, split_groups))
    samples = pd.read_csv(out / 'samples.csv')
    samples['structure_inchikey'] = samples.chemical_id
    samples['fingerprint_split_group'] = samples.drug.map(name_groups)
    assert samples.fingerprint_split_group.notna().all()
    samples.to_csv(out / 'samples.csv', index=False)
    drugs = pd.read_csv(out / 'drugs.csv')
    drugs['structure_inchikey'] = drugs.chemical_id
    drugs['fingerprint_split_group'] = drugs.drug.map(name_groups)
    drugs.to_csv(out / 'drugs.csv', index=False)
    # Regenerate every fingerprint from the persisted structure evidence.
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    persisted = drugs.set_index('drug').canonical_smiles.to_dict()
    for name, row in zip(names, values):
        reconstructed = generator.GetFingerprintAsNumPy(Chem.MolFromSmiles(persisted[name]))
        np.testing.assert_array_equal(row, reconstructed)
    fingerprints_to_groups = {}
    for row, group in zip(values, split_groups):
        key = row.astype(np.uint8).tobytes()
        assert key not in fingerprints_to_groups or fingerprints_to_groups[key] == group
        fingerprints_to_groups[key] = group
    assert len(fingerprints_to_groups) == len(set(split_groups))
    summary = json.loads((out / 'prep_summary.json').read_text(encoding='utf-8'))
    summary['n_full_inchikey_groups'] = len(set(inchikeys))
    summary['n_chemical_groups'] = len(set(split_groups))
    summary['n_fingerprint_split_groups'] = len(set(split_groups))
    summary['n_structure_groups_collapsed_for_splitting'] = len(set(inchikeys))-len(set(split_groups))
    summary['actual_drug_feature_type'] = 'RDKit Morgan radius2 1024bits largest fragment; complete uint8 fingerprint SHA256 split groups'
    pool_table = pd.read_csv(out / 'control_pools.csv')
    used_pools = pool_table[pool_table.control_pool.isin(samples.control_pool)]
    summary['n_control_pools_available'] = len(pool_table)
    summary['n_control_pools_used'] = len(used_pools)
    summary['n_used_control_pools'] = len(used_pools)
    summary['n_control_pools'] = len(used_pools)
    summary['n_control_instances_used'] = int(used_pools.n_control_instances.sum())
    summary['n_control_instances_used_by_solvent'] = used_pools.groupby('solvent').n_control_instances.sum().to_dict()
    summary['used_dose_units'] = sorted(samples.dose_unit.unique())
    summary['dose_unit_rule'] = 'Only finite positive dose_uM and explicit source pert_dose_unit=um admitted; aggregation is within this single unit.'
    source_obs = pd.read_csv(out / 'source/samples.csv')
    source_tr = source_obs[~source_obs.is_control]
    summary['source_treated_dose_units'] = source_tr.pert_dose_unit.value_counts().to_dict()
    assert samples.dose_unit.eq('uM').all() and source_tr.pert_dose_unit.eq('um').all()
    summary['fingerprint_group_policy'] = 'Identical full 1024bit fingerprints share a split group; structure-specific treatment conditions remain separate.'
    write_json(out / 'prep_summary.json', summary)
    verification = json.loads((out / 'verification.json').read_text(encoding='utf-8'))
    verification.update(n_chemical_groups=len(set(split_groups)), n_full_inchikey_groups=len(set(inchikeys)),
        identical_fingerprints_share_one_split_group=True, all_Morgan1024_regenerated_from_saved_SMILES=True,
        single_positive_uM_dose_unit_verified=True, used_control_pool_count_verified=True,
        fingerprint_group_hash='SHA256 of 1024 uint8 bytes; not a hash of InChIKey or chemical label')
    write_json(out / 'verification.json', verification)
    print(json.dumps(dict(phase=phase, conditions=len(samples), structures=len(set(inchikeys)),
        fingerprint_split_groups=len(set(split_groups)), fingerprint_verification='passed'), indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--phase', choices=['i', 'ii', 'both'], default='both')
    parser.add_argument('--repair-fingerprint-groups', action='store_true',
                        help='Update and verify only split-group metadata; matrix values unchanged')
    args = parser.parse_args()
    for phase in (['i', 'ii'] if args.phase == 'both' else [args.phase]):
        if not args.repair_fingerprint_groups: prepare(phase)
        fingerprint_split_groups(phase)
