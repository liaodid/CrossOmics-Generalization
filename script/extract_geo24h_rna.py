"""24 h RNA extraction against a frozen five-proteome metadata snapshot.

The same source is embedded in both standalone Colab notebooks. No training,
normalization, replicate averaging, gene mapping or inferred sample pairing.
"""
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone
import csv
import gzip
import hashlib
import io
import json
import platform
import re
import shutil

import numpy as np
import pandas as pd


def digest(path, uncompressed=False):
    h = hashlib.sha256()
    opener = gzip.open if uncompressed and str(path).endswith('.gz') else open
    with opener(path, 'rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def key(s):
    return re.sub(r'[^A-Z0-9]', '', str(s).upper())


def cell_key(s):
    # Do NOT collapse HepG2 C3a, MDA-MB-453 source variants or ambiguous ZR75.
    k = key(s)
    return {'M231': 'MDAMB231', 'M468': 'MDAMB468'}.get(k, k)


def read_soft(path):
    text = gzip.open(path, 'rt', encoding='utf-8').read()
    records = []
    for block in text.split('^SAMPLE = ')[1:]:
        row = {'gsm': block.splitlines()[0].strip()}
        for line in block.splitlines():
            if line.startswith('!Sample_title = '):
                row['title'] = line.split(' = ', 1)[1]
            elif line.startswith('!Sample_characteristics_ch1 = '):
                k, sep, value = line.split(' = ', 1)[1].partition(': ')
                if sep:
                    row[k.lower()] = value
            elif line.startswith('!Sample_data_processing = '):
                row['data_processing'] = row.get('data_processing', '') + line.split(' = ', 1)[1] + '\n'
        records.append(row)
    return records


def build_rna_metadata(headers, accession, geo):
    """Never use pandas-mangled duplicate headers or fabricate replicate/GSM IDs."""
    by_title = defaultdict(list)
    hcc_candidates = defaultdict(list)
    for g in geo:
        by_title[g['title']].append(g)
        if cell_key(g.get('cell line', '')) == 'HCC1143':
            title_parts = g['title'].split()[0].split('_', 2)
            if len(title_parts) == 3:
                hcc_candidates[title_parts[2].upper()].append(g['gsm'])
    occurrences = Counter()
    result = []
    for col, label in enumerate(headers, start=1):
        occurrences[label] += 1
        replicate = ''
        base = label
        m = re.search(r'_rep(\d+)$', base, flags=re.I)
        if m:
            replicate = m.group(1)
            base = base[:m.start()]
        if accession == 'GSE99116':
            cell, drug, dose, hours = base.split('_')
            hits = by_title[label]
            if len(hits) != 1:
                raise ValueError(f'GEO title is not unique/missing: {label}')
            g = hits[0]
            assert cell_key(g['cell line']) == cell_key(cell)
            assert key(g['agent']) == key(drug)
            assert float(g['time'].split()[0]) == float(hours)
            assert float(g['dose'].split()[0]) == float(dose)
            assert 'log2-transformed with an offset value of 1.0' in g['data_processing']
            gsm = g['gsm']
            candidates = [gsm]
            mapping = 'unique_exact_GEO_title'
            scale, namespace = 'log2_RPKM_plus1', 'Ensembl_gene_id_hg19'
            dose_unit, dose_evidence = 'uM', 'GEO_sample_characteristics'
        else:
            cell = 'HCC1143'
            drug, dose, hours = base.rsplit('_', 2)
            candidates = hcc_candidates[label.upper()]
            if not candidates:
                raise ValueError(f'No GEO condition evidence for {label}')
            # The original CSV loses well/library IDs. Occurrence order is not proof.
            gsm = ''
            mapping = 'condition_verified_individual_GSM_and_batch_unresolved'
            scale, namespace = 'raw_counts', 'NCBI_GeneID_hg38'
            dose_unit, dose_evidence = 'unresolved', 'numeric_header_only_unit_not_encoded'
        ctrl = drug.upper() in {'DMSO', 'UNTREATED', 'CONTROL'}
        ctype = {'DMSO': 'DMSO', 'UNTREATED': 'untreated', 'CONTROL': 'control_vehicle_unspecified'}.get(drug.upper(), '')
        sid = f'{accession}_col{col:04d}'
        result.append(dict(rna_sample_id=sid, source_column_index=col,
                           source_column_name=label, same_name_occurrence=occurrences[label],
                           rna_dataset=accession, cell_line=cell, cell_key=cell_key(cell),
                           drug_raw=drug, dose_value=float(dose) if dose else np.nan,
                           dose_unit=dose_unit, dose_evidence=dose_evidence,
                           time_h=float(hours), is_control=ctrl, control_type=ctype,
                           replicate_label=replicate, replicate_policy='retained_no_averaging',
                           batch='', gsm=gsm, gsm_candidates_json=json.dumps(candidates),
                           geo_mapping_status=mapping, value_scale=scale,
                           gene_namespace=namespace, time_evidence='matrix_header_and_GEO',
                           control_pairing_status='candidate_only_batch_not_resolved'))
    return pd.DataFrame(result)


def resolve_input(path, expected_name):
    p = Path(path)
    if p.is_file():
        return p
    if p.is_dir():
        matches = [q for q in p.rglob('*') if q.is_file() and q.name in [expected_name, expected_name + '.gz']]
        # A directory named xxx.csv containing the actual xxx.csv is supported.
        if len(matches) == 1:
            return matches[0]
        raise ValueError(f'Input folder has {len(matches)} candidates; specify an exact file: {p}')
    if Path(str(p) + '.gz').is_file():
        return Path(str(p) + '.gz')
    raise FileNotFoundError(str(p))


def extract(accession, input_path, assets, output, write_h5ad=True):
    assets, output = Path(assets), Path(output)
    manifest = json.loads((assets / 'source_manifest.json').read_text(encoding='utf-8'))
    for name, expected in manifest['asset_sha256'].items():
        # Each notebook embeds only its own GEO family file.
        if name.endswith('_family.soft.gz') and not name.startswith(accession):
            continue
        assert digest(assets / name) == expected, f'Support file checksum mismatch: {name}'
    spec = manifest['rna_inputs'][accession]
    input_path = resolve_input(input_path, spec['filename'])
    input_sha = digest(input_path, uncompressed=True)
    if input_sha != spec['sha256_uncompressed']:
        raise ValueError('表达矩阵与 2026-11-12 已核实版本不同。请先核对来源/列结构，不要直接复用旧映射。')
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise FileExistsError(f'Output directory must be empty: {output}')

    opener = gzip.open if input_path.suffix == '.gz' else open
    with opener(input_path, 'rt', encoding='utf-8-sig', newline='') as f:
        labels = next(csv.reader(f))[1:]
    # Explicit positional integer columns prevent automatic suffixes on duplicate names.
    df = pd.read_csv(input_path, header=0, names=['gene_id'] + list(range(1, len(labels) + 1)),
                     dtype={'gene_id': str})
    assert df['gene_id'].notna().all() and df['gene_id'].is_unique, 'Missing/duplicate feature IDs'
    values = df.iloc[:, 1:].to_numpy()
    assert np.issubdtype(values.dtype, np.number), 'Non-numeric expression matrix'
    assert np.isfinite(values).all() and (values >= 0).all(), 'Invalid values: inspect source; no silent filling'
    if accession == 'GSE186341':
        assert np.equal(values, np.floor(values)).all(), 'Raw counts must be integer'
    obs = build_rna_metadata(labels, accession, read_soft(assets / f'{accession}_family.soft.gz'))
    aliases = json.loads((assets / 'drug_aliases_verified.json').read_text(encoding='utf-8'))
    alias_map = {key(x['alias']): key(x['parent']) for x in aliases}
    evidence = {key(x['alias']): x['evidence'] for x in aliases}

    def drug_key(name):
        return alias_map.get(key(name), key(name))

    prot = pd.read_csv(assets / 'proteome_samples_24h.csv.gz', keep_default_na=False,
                       dtype={'protein_sample_id': str})
    assert prot[['protein_dataset', 'protein_sample_id']].duplicated().sum() == 0
    assert pd.to_numeric(prot.time_h).eq(24).all()
    prot['cell_key'] = prot.cell_line.map(cell_key)
    prot['drug_key'] = prot.drug_raw.map(drug_key)
    prot['drug_match_evidence'] = prot.drug_raw.map(lambda x: evidence.get(key(x), 'normalized_exact_name'))
    obs['drug_key'] = obs.drug_raw.map(drug_key)
    obs['condition_id'] = [f'{accession}|{c}|{d}|{dose}|{unit}|24h' if t == 24 else
                           f'{accession}|{c}|{d}|{dose}|{unit}|{t}h'
                           for c, d, dose, unit, t in zip(obs.cell_key, obs.drug_key, obs.dose_value, obs.dose_unit, obs.time_h)]
    singles = prot[prot.treatment_kind.eq('single')].copy()
    lookup = {(c, d): g for (c, d), g in singles.groupby(['cell_key', 'drug_key'])}
    selected, reasons, datasets = [], [], []
    for x in obs.itertuples(index=False):
        match = lookup.get((x.cell_key, x.drug_key))
        yes = x.time_h == 24 and not x.is_control and match is not None
        selected.append(yes)
        datasets.append('|'.join(sorted(match.protein_dataset.unique())) if yes else '')
        if x.time_h != 24:
            reasons.append('time_not_24h')
        elif x.is_control:
            reasons.append('control_pending_cell_scope')
        elif x.cell_key not in set(singles.cell_key):
            reasons.append('no_same_cell_in_proteomes')
        elif not yes:
            reasons.append('no_verified_same_drug_in_same_cell')
        else:
            reasons.append('matched_single_drug_cell_24h_dose_unrestricted')
    obs['included'] = selected
    obs['selection_reason'] = reasons
    obs['matched_protein_datasets'] = datasets
    matched_cells = set(obs.loc[obs.included, 'cell_key'])
    controls = obs.is_control & obs.time_h.eq(24) & obs.cell_key.isin(matched_cells)
    obs.loc[controls, 'included'] = True
    obs.loc[controls, 'selection_reason'] = 'same_cell_24h_control_candidate'
    obs.loc[obs.is_control & ~controls & obs.time_h.eq(24), 'selection_reason'] = 'control_without_matched_treatment'
    selected_obs = obs[obs.included].copy()
    selected_obs['matrix_row_index'] = range(len(selected_obs))
    treated = selected_obs[~selected_obs.is_control]
    out_controls = selected_obs[selected_obs.is_control]
    assert len(treated) > 0, 'No matched treatment; inspect metadata before exporting an empty matrix'
    assert selected_obs.rna_sample_id.is_unique and selected_obs.time_h.eq(24).all()
    X = values[:, selected_obs.source_column_index.to_numpy() - 1].T.copy()
    genes = df.gene_id.astype(str).tolist()

    links, matched_proteins = [], []
    for cid, g in treated.groupby('condition_id', sort=False):
        first = g.iloc[0]
        pg = lookup[(first.cell_key, first.drug_key)]
        for ds, group in pg.groupby('protein_dataset'):
            links.append(dict(rna_condition_id=cid, rna_dataset=accession, protein_dataset=ds,
                              cell_line=first.cell_line, drug_raw_rna=first.drug_raw,
                              drug_key=first.drug_key, rna_dose_value=first.dose_value,
                              rna_dose_unit=first.dose_unit, time_h=24,
                              protein_drugs_json=json.dumps(sorted(group.drug_raw.unique().tolist())),
                              protein_doses_uM_json=json.dumps(sorted(set(map(str, group.dose_uM)))),
                              match_evidence='|'.join(sorted(group.drug_match_evidence.unique())),
                              n_rna_samples=len(g), n_protein_samples=len(group),
                              rna_sample_ids_json=json.dumps(g.rna_sample_id.tolist()),
                              protein_sample_ids_json=json.dumps(group.protein_sample_id.tolist()),
                              pairing_scope='cross_study_condition_link_not_same_biological_sample',
                              dose_match_required=False))
            matched_proteins.append(group)
    matched = pd.concat(matched_proteins).drop_duplicates(['protein_dataset', 'protein_sample_id'])
    pcontrols = prot[prot.treatment_kind.eq('control')].merge(
        matched[['protein_dataset', 'cell_key']].drop_duplicates(), on=['protein_dataset', 'cell_key'], how='inner')
    coverage = []
    for ds in manifest['datasets']:
        p = singles[singles.protein_dataset.eq(ds)]
        cells = sorted(set(obs.loc[obs.time_h.eq(24) & ~obs.is_control, 'cell_key']) & set(p.cell_key))
        hit = matched[matched.protein_dataset.eq(ds)]
        rids = {rid for l in links if l['protein_dataset'] == ds for rid in json.loads(l['rna_sample_ids_json'])}
        coverage.append(dict(protein_dataset=ds, common_cell_keys='|'.join(cells),
                             n_matched_cell_drug_pairs=len(hit[['cell_key', 'drug_key']].drop_duplicates()),
                             n_rna_treated_samples=len(rids), n_protein_treated_samples=len(hit),
                             status='matched' if len(hit) else ('same_cell_but_no_verified_drug_overlap' if cells else 'no_same_cell')))
    pools = []
    for (cell, ctype), g in out_controls.groupby(['cell_key', 'control_type'], sort=False):
        pools.append(dict(control_pool_id=f'{accession}|{cell}|24h|{ctype}', cell_key=cell,
                          time_h=24, control_type=ctype, n_samples=len(g),
                          rna_sample_ids_json=json.dumps(g.rna_sample_id.tolist()),
                          status='candidate_only_batch_not_resolved'))
    candidate_rows = []
    for x in treated.itertuples(index=False):
        candidate_rows.append(dict(rna_sample_id=x.rna_sample_id,
                                   candidate_pool_ids_json=json.dumps([p['control_pool_id'] for p in pools if p['cell_key'] == x.cell_key]),
                                   status='not_automatically_paired_or_averaged'))

    def save(frame, name):
        frame.to_csv(output / name, index=False, encoding='utf-8-sig')

    save(obs, 'all_rna_columns_audit.csv')
    save(selected_obs, 'matched_rna_obs.csv')
    save(obs[~obs.included], 'excluded_rna_columns.csv')
    save(pd.DataFrame(links), 'condition_links.csv')
    save(matched, 'matched_protein_samples.csv')
    save(pcontrols, 'protein_control_candidates.csv')
    save(pd.DataFrame(coverage), 'coverage_by_proteome.csv')
    save(pd.DataFrame(pools), 'rna_control_pools.csv')
    save(pd.DataFrame(candidate_rows), 'rna_control_candidates.csv')
    save(pd.DataFrame(aliases), 'verified_drug_aliases.csv')
    qc = selected_obs[['rna_sample_id', 'source_column_name', 'is_control']].copy()
    qc['n_features_gt_zero'] = (X > 0).sum(axis=1)
    qc['zero_fraction'] = (X == 0).mean(axis=1)
    qc['value_sum_not_library_size_if_log_data'] = X.sum(axis=1)
    qc['all_zero_flag'] = np.equal(X, 0).all(axis=1)
    save(qc, 'sample_qc.csv')
    feature = pd.DataFrame(dict(feature_index=range(len(genes)), gene_id=genes,
                                gene_namespace=selected_obs.gene_namespace.iloc[0]))
    save(feature, 'genes.csv')
    expression = pd.DataFrame(X, index=selected_obs.rna_sample_id.tolist(), columns=genes)
    expression.index.name = 'rna_sample_id'
    expression.to_csv(output / 'matched_rna_expression.csv.gz', compression='gzip')
    np.savez_compressed(output / 'matched_rna_expression.npz', X=X,
                        sample_ids=np.asarray(expression.index, dtype=str), gene_ids=np.asarray(genes, dtype=str))
    if write_h5ad:
        import anndata as ad
        hobs = selected_obs.set_index('rna_sample_id').copy()
        for c in hobs:
            if hobs[c].dtype == object or pd.api.types.is_string_dtype(hobs[c]):
                hobs[c] = hobs[c].fillna('').astype(str).astype(object)
        var = feature.set_index('gene_id').copy()
        var['gene_namespace'] = var.gene_namespace.astype(str).astype(object)
        a = ad.AnnData(X=X, obs=hobs, var=var)
        a.uns['value_scale'] = str(selected_obs.value_scale.iloc[0])
        a.uns['extraction_rule'] = manifest['rule']
        a.uns['source_sha256_uncompressed'] = input_sha
        a.uns['control_pairing'] = 'candidate only; no control subtraction performed'
        a.uns['gene_mapping'] = 'original IDs retained; no cross-omics gene mapping'
        a.write_h5ad(output / 'matched_rna_with_controls.h5ad', compression='gzip', convert_strings_to_categoricals=False)
        restored = ad.read_h5ad(output / 'matched_rna_with_controls.h5ad')
        assert np.array_equal(restored.X, X)
        assert restored.obs_names.tolist() == expression.index.tolist()
        assert restored.var_names.tolist() == genes
    restored_npz = np.load(output / 'matched_rna_expression.npz', allow_pickle=False)
    assert np.array_equal(restored_npz['X'], X)
    assert restored_npz['sample_ids'].tolist() == expression.index.tolist()

    summary = dict(accession=accession, input_shape_genes_by_samples=list(values.shape),
                   output_shape_samples_by_genes=list(X.shape), n_treated=len(treated),
                   n_control_candidates=len(out_controls), n_control_pools=len(pools),
                   n_cell_drug_pairs=len(treated[['cell_key', 'drug_key']].drop_duplicates()),
                   n_dose_specific_conditions=treated.condition_id.nunique(),
                   n_unique_matched_protein_samples=len(matched),
                   value_scale=selected_obs.value_scale.iloc[0],
                   matched_cells=sorted(treated.cell_line.unique().tolist()),
                   matched_drugs=sorted(treated.drug_raw.unique().tolist()),
                   n_all_zero_selected_samples=int(qc.all_zero_flag.sum()),
                   original_header_duplicates=len(labels) - len(set(labels)),
                   coverage=coverage, time_h=24, dose_match_required=False,
                   no_averaging=True, no_normalization=True, no_cross_omics_gene_mapping=True,
                   no_same_sample_pairing=True,
                   caveats=['Cross-study links are not paired biological specimens.',
                            'Controls are candidates; plate/batch pairing unresolved.',
                            'HCC1143 duplicate column names do not identify individual GEO accessions.',
                            'HCC1143 numeric doses retained; header does not encode units.',
                            'GSE99116 values already log2(RPKM+1); do not log-transform again.'])
    provenance = dict(created_utc=datetime.now(timezone.utc).isoformat(), snapshot=manifest,
                      input_file=input_path.name, input_sha256_uncompressed=input_sha,
                      python=platform.python_version(), pandas=pd.__version__, numpy=np.__version__,
                      output_sha256={p.name: digest(p) for p in output.iterdir() if p.is_file()})
    (output / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    (output / 'provenance.json').write_text(json.dumps(provenance, ensure_ascii=False, indent=2), encoding='utf-8')
    return summary


def publish_to_drive(local_output, drive_base, tag):
    """Sequential copy plus hash checks; COMPLETE is written last, no overwrites."""
    local_output, drive_base = Path(local_output), Path(drive_base)
    destination = drive_base / 'results' / tag
    if destination.exists():
        raise FileExistsError(f'Choose a new RUN_TAG; existing results preserved: {destination}')
    destination.mkdir(parents=True)
    items = {}
    for p in sorted(local_output.iterdir()):
        if not p.is_file():
            continue
        target = destination / p.name
        shutil.copyfile(p, target)
        expected = digest(p)
        assert digest(target) == expected, f'Drive copy checksum failed: {p.name}'
        items[p.name] = expected
    (destination / 'COMPLETE.json').write_text(json.dumps(dict(complete=True, sha256=items), indent=2), encoding='utf-8')
    return destination
