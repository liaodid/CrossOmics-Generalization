"""Execute the actual notebooks locally, replacing only Colab mount/config.

Uses real input matrices and embedded metadata; checks positional identity,
24 h exclusion, counts/log-scale preservation and Drive-copy protocol locally.
No Google Drive authentication or cloud execution is claimed.
"""
from pathlib import Path
import ast
import contextlib
import csv
import hashlib
import io
import json
import shutil
import tempfile
import uuid

import anndata as ad
import nbformat
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / 'reports/rna24h-proteome-alignment-2026-11-12'
REPORT.mkdir(parents=True, exist_ok=True)
specs = [
    ('GSE186341', 'GSE18', 'GSE186341_HCC1143_dream_counts.csv',
     'gse186341_hcc1143_24h_proteome_alignment_drive.ipynb', (136, 25040), 16, 120),
    ('GSE99116', 'GSE99', 'GSE99116_RPKM_acute.csv',
     'gse99116_24h_proteome_alignment_drive.ipynb', (40, 49885), 33, 7),
]
checks = []
for acc, folder, filename, nbname, expected_shape, nt, nc in specs:
    notebook = nbformat.read(ROOT / 'colab' / nbname, as_version=4)
    nbformat.validate(notebook)
    work = Path(tempfile.mkdtemp(prefix=acc + '_', dir=ROOT / 'tmp'))
    source = ROOT / 'data' / folder / filename / filename
    assets = work / 'assets'
    assets.mkdir()
    run_tag = 'local_validation_' + uuid.uuid4().hex[:8]
    namespace = dict(ACCESSION=acc, EXPECTED_FILENAME=filename, INPUT_PATH=source,
                     BASE=work / 'simulated_drive', RUN_TAG=run_tag, WORK=work,
                     ASSETS=assets, LOCAL_OUTPUT=work / 'results', Path=Path,
                     json=json, shutil=shutil, tempfile=tempfile, display=lambda *a: None)
    import base64, gzip
    namespace.update(base64=base64, gzip=gzip)
    log = io.StringIO()
    executed = 0
    with contextlib.redirect_stdout(log):
        for cell in notebook.cells:
            if cell.cell_type != 'code':
                continue
            text = cell.source
            if text.startswith('%pip') or "drive.mount('/content/drive')" in text:
                continue
            ast.parse(text)
            exec(compile(text, nbname, 'exec'), namespace)
            executed += 1
    destination = namespace['DESTINATION']
    summary = json.loads((destination / 'summary.json').read_text(encoding='utf-8'))
    assert tuple(summary['output_shape_samples_by_genes']) == expected_shape
    assert summary['n_treated'] == nt and summary['n_control_candidates'] == nc
    observations = pd.read_csv(destination / 'matched_rna_obs.csv', keep_default_na=False)
    protein = pd.read_csv(destination / 'matched_protein_samples.csv')
    assert observations.time_h.eq(24).all()
    assert protein.time_h.eq(24).all() and protein.treatment_kind.eq('single').all()
    assert set(protein.protein_dataset) == {'PTDS'}
    matrix = np.load(destination / 'matched_rna_expression.npz', allow_pickle=False)
    # Independent source reading: select by numeric position, never transformed name.
    original = pd.read_csv(source, index_col=0)
    expected = original.iloc[:, observations.source_column_index.to_numpy() - 1].to_numpy().T
    assert np.array_equal(expected, matrix['X'])
    assert original.index.astype(str).tolist() == matrix['gene_ids'].tolist()
    assert observations.rna_sample_id.tolist() == matrix['sample_ids'].tolist()
    restored_csv = pd.read_csv(destination / 'matched_rna_expression.csv.gz', index_col=0, float_precision='round_trip')
    assert np.array_equal(restored_csv.values, matrix['X'])
    assert restored_csv.index.tolist() == matrix['sample_ids'].tolist()
    assert restored_csv.columns.tolist() == matrix['gene_ids'].tolist()
    restored = ad.read_h5ad(destination / 'matched_rna_with_controls.h5ad')
    assert np.array_equal(restored.X, matrix['X'])
    assert namespace['cell_key']('HepG2 C3a') != namespace['cell_key']('HepG2')
    assert namespace['cell_key']('MCF-10A') != namespace['cell_key']('MCF7')
    # Compressed and plain user downloads have exactly the same underlying bytes.
    compressed = ROOT / 'data' / folder / (filename + '.gz')
    assert namespace['digest'](compressed, uncompressed=True) == namespace['digest'](source)
    if acc == 'GSE186341':
        assert observations.source_column_name.duplicated().any()
        assert observations.rna_sample_id.is_unique
        assert observations.gsm.eq('').all()
        assert observations[observations.is_control].control_type.value_counts().to_dict() == {'DMSO': 60, 'untreated': 60}
    else:
        assert observations.gsm.str.startswith('GSM').all() and observations.gsm.is_unique
        assert observations.value_scale.eq('log2_RPKM_plus1').all()
        assert observations.loc[~observations.is_control, 'drug_raw'].nunique() == 2
        audit = pd.read_csv(destination / 'all_rna_columns_audit.csv')
        assert ((audit.time_h == 6) & ~audit.included).sum() == 60
    complete = json.loads((destination / 'COMPLETE.json').read_text(encoding='utf-8'))
    assert complete['complete']
    for name, sha in complete['sha256'].items():
        assert namespace['digest'](destination / name) == sha
    try:
        namespace['publish_to_drive'](namespace['LOCAL_OUTPUT'], namespace['BASE'], run_tag)
    except FileExistsError:
        pass
    else:
        raise AssertionError('Must not overwrite prior output directory')
    final = REPORT / acc
    if final.exists():
        raise FileExistsError(f'Local report already exists: {final}')
    shutil.copytree(destination, final)
    (REPORT / f'{acc}_execution.log').write_text(log.getvalue(), encoding='utf-8')
    checks.append(dict(accession=acc, notebook=nbname, executed_code_cells=executed,
                       shape=list(expected_shape), n_treated=nt, n_controls=nc,
                       real_matrix_equality=True, csv_npz_h5ad_row_column_identity=True,
                       compressed_input_equivalent=True, strict_time_and_single_agent_check=True,
                       drive_copy_test='local_filesystem_simulation_only', no_overwrite_check=True,
                       actual_google_colab_or_drive_execution=False))
    print('PASS', acc, summary['output_shape_samples_by_genes'], nt, nc, flush=True)
(REPORT / 'validation.json').write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding='utf-8')
