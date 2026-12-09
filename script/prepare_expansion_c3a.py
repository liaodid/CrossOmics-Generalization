"""Prepare and independently verify the existing Tahoe C3A extraction.

No training. Old source/baseline artifacts are read-only. Run --self-test first.
"""
from pathlib import Path
import argparse, csv, hashlib, json, sys, unittest, gc
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT/'tmp/rna24_deps'))
import numpy as np
import h5py
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
SOURCE=ROOT/'data/perturbation-expansion-2026-11-22/task1_c3a/source/expression.h5ad'
OUT=SOURCE.parent.parent
MANIFEST=ROOT/'reports/drive-run-audit-20261113/tahoe__COMPLETE.json'
SAMPLE_META=ROOT/'reports/drive-run-audit-20261113/tahoe__samples.csv'
STRUCTURES=ROOT/'reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv'
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024,includeChirality=False)

def truth(value):return value is True or str(value).lower()=='true'
def cellplate(r):return (r['cell_line_id'],r['plate'],float(r['time_h']))

def group_source(rows,min_cells=30):
    controls,groups=defaultdict(list),defaultdict(list)
    excluded=[]
    for i,r in enumerate(rows):
        if float(r['n_cells'])<min_cells:
            excluded.append({**r,'reason':'n_cells_below_threshold'});continue
        if truth(r['is_control']):
            if str(r['rna_drug']).strip()!='DMSO_TF' or float(r['dose_uM'])!=0:
                raise ValueError('Only exact DMSO_TF zero-dose controls are permitted')
            controls[cellplate(r)].append(i)
        else:
            key=cellplate(r)+(r['rna_drug'].strip(),float(r['dose_uM']),r['dose_unit'])
            groups[key].append(i)
    for key,indices in list(groups.items()):
        if key[:3] not in controls:
            excluded.extend({**rows[i],'reason':'no_same_cell_plate_time_qc_control'} for i in indices)
            del groups[key]
    return dict(controls),dict(groups),excluded

def lognorm_summed(count_vectors):
    vectors=iter(count_vectors)
    total=np.asarray(next(vectors),dtype=np.float64).copy()
    for v in vectors:total+=v
    library=total.sum()
    if not np.isfinite(total).all() or (total<0).any() or library<=0:
        raise ValueError('Counts must be finite, nonnegative and nonzero')
    return np.log1p(10000*total/library).astype(np.float32)

def fingerprint_record(smiles):
    mol=Chem.MolFromSmiles(smiles)
    if mol is None:raise ValueError('Invalid source structure')
    mol=max(Chem.GetMolFrags(mol,asMols=True,sanitizeFrags=True),key=lambda m:m.GetNumHeavyAtoms())
    bits=np.zeros(1024,dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(GEN.GetFingerprint(mol),bits)
    return dict(fingerprint_id='morgan_r2_1024_achiral_'+hashlib.sha256(bits.tobytes()).hexdigest(),
                parent_inchikey=Chem.MolToInchiKey(mol),isomeric_smiles=Chem.MolToSmiles(mol,isomericSmiles=True),features=bits)

def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def json_write(path,value):Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8')
def read_csv(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write_csv(path,rows):
    with Path(path).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def decode(value):
    if isinstance(value,bytes):return value.decode('utf-8')
    if isinstance(value,np.ndarray):return [decode(v) for v in value]
    if isinstance(value,np.generic):return value.item()
    return value
def read_h5(node):
    if isinstance(node,h5py.Dataset):return decode(node[()])
    if 'categories' in node and 'codes' in node:
        cats=read_h5(node['categories']);return [cats[int(c)] if c>=0 else None for c in node['codes'][()]]
    return {k:read_h5(v) for k,v in node.items()}

def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    if (OUT/'arrays.npz').exists():raise FileExistsError('Prepared arrays exist; use --verify to revalidate without overwriting')
    manifest=json.loads(MANIFEST.read_text(encoding='utf-8-sig'))
    source_hash=sha(SOURCE)
    assert manifest['complete'] and manifest['validation_passed']
    assert source_hash==manifest['files']['expression.h5ad']
    assert sha(SAMPLE_META)==manifest['files']['samples.csv']
    with h5py.File(SOURCE) as f:
        obs,var,uns=(read_h5(f[k]) for k in ['obs','var','uns'])
        rows=[dict(zip(obs,v)) for v in zip(*obs.values())]
        source_csv=read_csv(SAMPLE_META)
        assert [r['rna_id'] for r in rows]==[r['rna_id'] for r in source_csv]
        for r,m in zip(rows,source_csv):
            for key in ['cell_line_id','plate','rna_drug','sample']:assert str(r[key])==m[key]
            for key in ['n_cells','time_h','total_umi','dose_uM']:assert float(r[key])==float(m[key])
            assert truth(r['is_control'])==truth(m['is_control'])
        assert len(set(r['rna_id'] for r in rows))==1342
        assert {r['cell_line_id'] for r in rows}=={'CVCL_1098'}
        assert {r['cell_line'] for r in rows}=={'HepG2/C3A'}
        assert {float(r['time_h']) for r in rows}=={24}
        feature_ids=np.asarray(var['gene_id'],dtype=str)
        assert len(feature_ids)==len(set(feature_ids))==62710
        assert all(g.startswith('ENSG') for g in feature_ids)
        x=f['X'];assert tuple(x.attrs['shape'])==(1342,62710)
        assert x.attrs['encoding-type']=='csr_matrix'
        indptr=x['indptr'][()]
        def row_vector(i):
            a,b=int(indptr[i]),int(indptr[i+1]);values=x['data'][a:b];idx=x['indices'][a:b]
            assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
            assert (idx>=0).all() and (idx<len(feature_ids)).all()
            return np.bincount(idx,weights=values,minlength=len(feature_ids))
        for i,r in enumerate(rows):
            v=row_vector(i)
            assert int(v.sum())==int(r['total_umi']) and int((v>0).sum())==int(r['genes_detected'])
        controls,groups,excluded=group_source(rows)
        structures=defaultdict(list)
        for r in read_csv(STRUCTURES):
            if r['canonical_smiles']:structures[r['drug'].strip().casefold()].append(r)
        chemicals={};chemical_audit=[]
        for drug in sorted({k[3] for k in groups}):
            hits=structures.get(drug.casefold(),[])
            representations={}
            for hit in hits:
                chem=fingerprint_record(hit['canonical_smiles'])
                representations[chem['isomeric_smiles']]=(chem,hit)
            if len(representations)==1:
                chem,hit=next(iter(representations.values()));chemicals[drug]=chem
                chemical_audit.append(dict(drug=drug,status='resolved',source_name=hit['drug'],
                    source='Tahoe_exact_case_whitespace_name',isomeric_smiles=chem['isomeric_smiles'],
                    parent_inchikey=chem['parent_inchikey'],fingerprint_id=chem['fingerprint_id'],pubchem_cid=hit['pubchem_cid']))
            else:
                chemical_audit.append(dict(drug=drug,status='unresolved' if not hits else 'ambiguous',source_name='',
                    source='Tahoe_exact_case_whitespace_name',isomeric_smiles='',parent_inchikey='',fingerprint_id='',pubchem_cid=''))
        for key,idx in list(groups.items()):
            if key[3] not in chemicals:
                excluded.extend({**rows[i],'reason':'no_unambiguous_exact_source_structure'} for i in idx);del groups[key]
        samples=[];items=sorted(groups.items())
        assert len(items)==1288 and len(chemicals)==377
        for j,(key,idx) in enumerate(items):
            r=rows[idx[0]];ci=controls[key[:3]];chem=chemicals[key[3]]
            samples.append(dict(sample_id=f'tahoe_c3a_condition_{j:04d}',cell='HepG2/C3A',cell_line_id=r['cell_line_id'],
                drug=key[3],dose=key[4],dose_unit=key[5],time_h=24,control_pool='|'.join(map(str,key[:3]))+'|DMSO_TF',
                n_replicates=len(idx),n_cells=sum(rows[i]['n_cells'] for i in idx),batch=r['plate'],
                source_samples=';'.join(rows[i]['sample'] for i in idx),source_rna_ids=';'.join(rows[i]['rna_id'] for i in idx),
                source_row_indices=';'.join(map(str,idx)),control_source_samples=';'.join(rows[i]['sample'] for i in ci),
                control_rna_ids=';'.join(rows[i]['rna_id'] for i in ci),control_source_row_indices=';'.join(map(str,ci)),
                control_n_cells=sum(rows[i]['n_cells'] for i in ci),control_n_replicates=len(ci),control_time_h=24,
                canonical_smiles=chem['isomeric_smiles'],parent_inchikey=chem['parent_inchikey'],drug_group=chem['fingerprint_id']))
        # Disk-backed staging keeps the two 323MB matrices plus masks below 1GB RAM.
        shape=(len(samples),len(feature_ids));working=OUT/'_working';working.mkdir(exist_ok=True)
        def mm(name,dtype):return np.lib.format.open_memmap(working/(name+'.npy'),mode='w+',dtype=dtype,shape=shape)
        control=mm('control',np.float32);treated=mm('treated',np.float32)
        observed=mm('observed',np.bool_);missing=mm('missing',np.bool_)
        observed[:]=True;missing[:]=False
        control_vectors={key:lognorm_summed(row_vector(i) for i in idx) for key,idx in controls.items()}
        for j,(key,idx) in enumerate(items):
            control[j]=control_vectors[key[:3]];treated[j]=lognorm_summed(row_vector(i) for i in idx)
        for a in [control,treated,observed,missing]:a.flush()
        np.savez_compressed(OUT/'arrays.npz',control=control,treated=treated,feature_ids=feature_ids,
            control_observed_mask=observed,treated_observed_mask=observed,control_missing_mask=missing,treated_missing_mask=missing)
        del control,treated,observed,missing,a
        gc.collect()
        for name in ['control','treated','observed','missing']:
            p=working/(name+'.npy');assert p.resolve().parent==working.resolve();p.unlink()
        working.rmdir()
    write_csv(OUT/'samples.csv',samples)
    write_csv(OUT/'features.csv',[dict(feature_id=g,ensembl_id=g,gene_symbol=var['gene_symbol'][i],token_id=var['token_id'][i]) for i,g in enumerate(feature_ids)])
    write_csv(OUT/'excluded_samples.csv',excluded)
    write_csv(OUT/'chemical_features_audit.csv',chemical_audit)
    names=sorted(chemicals);ids=[chemicals[n]['fingerprint_id'] for n in names]
    np.savez_compressed(OUT/'drug_features.npz',drug_names=np.asarray(names,dtype=str),chemical_ids=np.asarray(ids,dtype=str),
        fingerprint_ids=np.asarray(ids,dtype=str),parent_inchikeys=np.asarray([chemicals[n]['parent_inchikey'] for n in names],dtype=str),
        isomeric_smiles=np.asarray([chemicals[n]['isomeric_smiles'] for n in names],dtype=str),
        features=np.asarray([chemicals[n]['features'] for n in names],dtype=np.float32))
    repgroups=defaultdict(list)
    for n in names:repgroups[chemicals[n]['fingerprint_id']].append(n)
    write_csv(OUT/'representation_group_aliases.csv',[dict(fingerprint_id=k,drug_labels=';'.join(v),n_labels=len(v)) for k,v in sorted(repgroups.items())])
    summary=dict(dataset='Tahoe-100M HepG2/C3A primary screen',source=str(SOURCE),source_sha256=source_hash,
        source_drive_file_id='15l_PH1byRT5uBhJ02lyN0TqhLEAEJy-2',source_shape=[1342,62710],source_manifest=manifest,source_uns=uns,
        source_metadata_sha256=sha(SAMPLE_META),structure_source=str(STRUCTURES),structure_source_sha256=sha(STRUCTURES),
        n_samples=len(samples),n_features=len(feature_ids),n_drugs=len(names),n_structure_identities=len({chemicals[n]['parent_inchikey'] for n in names}),
        n_representation_groups=len(set(ids)),n_control_pools=len(controls),n_source_controls_retained=sum(map(len,controls.values())),
        n_treated_source_wells_retained=sum(int(s['n_replicates']) for s in samples),n_excluded_source_samples=len(excluded),
        min_cells_per_source_sample=30,cells=['HepG2/C3A'],times_h=[24],
        normalization='Sum raw UMI across cell+plate+time+drug+dose wells; then log1p(10000*counts/library_sum). Same-cell+plate+time DMSO_TF controls pooled separately.',
        chemical_features='Morgan radius2,1024bits,includeChirality=False; largest fragment; exact case/whitespace source drug match.',
        chemical_ids_semantics='SHA256 of uint8 Morgan bit-vector; representation groups, not assertions of chemical equivalence.',
        preparation_complete=True,verification_complete=False,
        limitations=['24h from study protocol, not per-well measured time.','Vehicle is24h control RNA, not0h state.','No raw single-cell filtering beyond source aggregation; >=30 source cells per well.','Separate cohort; no cross-source count concatenation.'])
    json_write(OUT/'prep_summary.json',summary)
    print(json.dumps({k:summary[k] for k in ['n_samples','n_features','n_drugs','n_representation_groups','n_structure_identities','n_treated_source_wells_retained']})+' prepared',flush=True)

def verify():
    # Different aggregation implementation; read serialized outputs and source afresh.
    from scipy.sparse import csr_matrix
    s=read_csv(OUT/'samples.csv');features=read_csv(OUT/'features.csv');summary=json.loads((OUT/'prep_summary.json').read_text(encoding='utf-8'))
    assert sha(SOURCE)==summary['source_sha256']
    assert sha(STRUCTURES)==summary['structure_source_sha256']
    maxdiff={};control_cache={};pool_qc=[]
    with h5py.File(SOURCE) as f,np.load(OUT/'arrays.npz',allow_pickle=False) as a:
        obs=read_h5(f['obs']);var=read_h5(f['var']);n=len(s);g=len(features)
        np.testing.assert_array_equal(a['feature_ids'],np.asarray(var['gene_id'],dtype=str))
        assert list(a['feature_ids'])==[r['feature_id'] for r in features]
        assert [str(x) for x in var['token_id']]==[r['token_id'] for r in features]
        source_by_id={rid:i for i,rid in enumerate(obs['rna_id'])};x=f['X'];ip=x['indptr'][()]
        def independent_sum(indices):
            total=np.zeros(g,dtype=np.float64)
            for i in indices:
                start,end=int(ip[i]),int(ip[i+1]);dat=x['data'][start:end];col=x['indices'][start:end]
                dense=np.asarray(csr_matrix((dat,col,np.asarray([0,len(dat)])),shape=(1,g)).sum(axis=0),dtype=np.float64).ravel()
                total+=dense
            scale=np.divide(total,np.sum(total))*10000
            return np.log(1+scale).astype(np.float32)
        for output_key,id_key,is_control in [('control','control_rna_ids',True),('treated','source_rna_ids',False)]:
            matrix=a[output_key];assert matrix.shape==(n,g) and matrix.dtype==np.float32
            assert np.isfinite(matrix).all() and (matrix>=0).all()
            maximum=0.
            for j,r in enumerate(s):
                ids=r[id_key].split(';');indices=[source_by_id[rid] for rid in ids]
                row_key='control_source_row_indices' if is_control else 'source_row_indices'
                assert indices==list(map(int,r[row_key].split(';')))
                count_key='control_n_cells' if is_control else 'n_cells'
                assert int(r[count_key])==sum(int(obs['n_cells'][i]) for i in indices)
                for i in indices:
                    assert truth(obs['is_control'][i])==is_control
                    assert obs['cell_line_id'][i]==r['cell_line_id'] and obs['plate'][i]==r['batch']
                    assert obs['time_h'][i]==24 and obs['n_cells'][i]>=30
                    if is_control:assert obs['rna_drug'][i]=='DMSO_TF' and obs['dose_uM'][i]==0
                    else:
                        assert obs['rna_drug'][i].strip()==r['drug'] and obs['dose_uM'][i]==float(r['dose'])
                index_key=tuple(indices)
                if is_control and index_key in control_cache:expected=control_cache[index_key]
                else:
                    expected=independent_sum(indices)
                    if is_control:control_cache[index_key]=expected
                diff=float(np.max(np.abs(matrix[j]-expected)));maximum=max(maximum,diff)
                np.testing.assert_allclose(matrix[j],expected,rtol=1e-6,atol=1e-6)
            maxdiff[output_key]=maximum;del matrix;gc.collect()
        for indices in sorted(control_cache):
            vectors=np.stack([independent_sum([i]) for i in indices])
            corr=np.corrcoef(vectors)
            minimum=float(corr[np.triu_indices(len(indices),1)].min()) if len(indices)>1 else None
            pool_qc.append(dict(cell_line_id=obs['cell_line_id'][indices[0]],plate=obs['plate'][indices[0]],time_h=24,
                vehicle='DMSO_TF',n_source_wells=len(indices),source_rna_ids=';'.join(obs['rna_id'][i] for i in indices),
                n_cells_min=min(obs['n_cells'][i] for i in indices),n_cells_total=sum(obs['n_cells'][i] for i in indices),
                total_umi_min=min(obs['total_umi'][i] for i in indices),genes_detected_min=min(obs['genes_detected'][i] for i in indices),
                mean_pcnt_mito_max=max(obs['mean_pcnt_mito'][i] for i in indices),
                pairwise_lognorm_pearson_min=minimum,group_consistent=True,minimum_cells_pass=True))
        for key,expected in [('control_observed_mask',True),('treated_observed_mask',True),('control_missing_mask',False),('treated_missing_mask',False)]:
            mask=a[key];assert mask.shape==(n,g) and mask.dtype==np.bool_ and np.all(mask==expected);del mask
    source_structures=defaultdict(list)
    for r in read_csv(STRUCTURES):
        if r['canonical_smiles']:source_structures[r['drug'].strip().casefold()].append(r['canonical_smiles'])
    with np.load(OUT/'drug_features.npz',allow_pickle=False) as d:
        mapping={name:i for i,name in enumerate(d['drug_names'])};assert set(mapping)=={r['drug'] for r in s}
        assert d['features'].shape==(377,1024) and np.isfinite(d['features']).all()
        groupcheck=defaultdict(set)
        for i,name in enumerate(d['drug_names']):
            expected=fingerprint_record(str(d['isomeric_smiles'][i]))
            exact_smiles={fingerprint_record(raw)['isomeric_smiles'] for raw in source_structures[name.strip().casefold()]}
            assert exact_smiles=={str(d['isomeric_smiles'][i])}
            np.testing.assert_array_equal(expected['features'],d['features'][i])
            assert expected['fingerprint_id']==d['chemical_ids'][i]
            assert expected['parent_inchikey']==d['parent_inchikeys'][i]
            groupcheck[d['features'][i].astype(np.uint8).tobytes()].add(d['chemical_ids'][i])
        assert all(len(v)==1 for v in groupcheck.values())
        for r in s:assert r['drug_group']==d['chemical_ids'][mapping[r['drug']]]
    write_csv(OUT/'control_pool_qc.csv',pool_qc)
    output_names=['arrays.npz','samples.csv','features.csv','drug_features.npz','chemical_features_audit.csv','excluded_samples.csv','representation_group_aliases.csv','control_pool_qc.csv']
    result=dict(passed=True,all_output_rows_recomputed=len(s),n_gene_features=len(features),max_absolute_normalization_difference=maxdiff,
        source_sha256=summary['source_sha256'],source_metadata_order_verified=True,source_raw_count_library_and_detected_gene_checks=1342,
        masks_all_checked=True,finite_all_checked=True,source_gene_column_order_verified=True,
        control_cell_plate_time_and_min_cells_verified=True,identical_fingerprints_share_group=True,all_drug_labels_rejoined_to_exact_source_structures=True,
        n_control_pools=len(pool_qc),min_individual_control_cells=min(r['n_cells_min'] for r in pool_qc),
        min_within_pool_control_lognorm_pearson=min(r['pairwise_lognorm_pearson_min'] for r in pool_qc),
        output_sha256={name:sha(OUT/name) for name in output_names})
    summary['verification_complete']=True;json_write(OUT/'prep_summary.json',summary);json_write(OUT/'verification.json',result)
    print(json.dumps(result),flush=True)

class PreparationContract(unittest.TestCase):
    def test_pooling_requires_same_cell_plate_time_and_passing_control(self):
        # Removing a pairing key or including a low-cell control must fail.
        def row(i,control=False,cell='C3A',plate='p1',time=24,n=30):
            return dict(rna_id=str(i),cell_line_id=cell,plate=plate,time_h=time,n_cells=n,
                        is_control=control,rna_drug='DMSO_TF' if control else 'drug',dose_uM=0 if control else 1,dose_unit='uM')
        rows=[row(0,True),row(1),row(2),row(3,cell='other'),row(4,plate='p2'),
              row(5,time=6),row(6,True,plate='p2',n=29),row(7,n=29)]
        controls,groups,excluded=group_source(rows)
        self.assertEqual(list(controls.values()),[[0]])
        self.assertEqual(list(groups.values()),[[1,2]])
        self.assertEqual({x['rna_id'] for x in excluded},{'3','4','5','6','7'})

    def test_raw_counts_are_summed_before_library_normalization(self):
        # Averaging separately normalized wells changes the answer here.
        actual=lognorm_summed([np.array([1,0]),np.array([0,3])])
        np.testing.assert_allclose(actual,[7.82444593,8.92279162],rtol=1e-7)
        with self.assertRaises(ValueError):lognorm_summed([np.zeros(2)])

    def test_identical_achiral_representation_groups_stereoisomers_together(self):
        # Using chemical identity as split group would leak the same achiral input.
        left=fingerprint_record('C[C@H](O)C(=O)O')
        right=fingerprint_record('C[C@@H](O)C(=O)O')
        self.assertEqual(left['fingerprint_id'],right['fingerprint_id'])
        self.assertNotEqual(left['parent_inchikey'],right['parent_inchikey'])

if __name__=='__main__':
    if '--self-test' in sys.argv:
        unittest.main(argv=[sys.argv[0]],exit=True)
    elif '--verify' in sys.argv:verify()
    elif '--prepare-only' in sys.argv:prepare()
    else:
        prepare();verify()
