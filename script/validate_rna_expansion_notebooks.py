"""Local real-metadata and numerical extraction checks, not a full cloud run."""
from pathlib import Path
import sys, json, shutil, gzip, importlib, tempfile
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/rna24_deps'),str(ROOT/'tmp/rna_expansion_deps'),str(ROOT/'script')]
import numpy as np
import pandas as pd
from scipy import sparse
import h5py
import anndata as ad
import rna_expansion_common as common
import rna_expand_lincs as lincs
import rna_expand_sciplex as sci
import rna_expand_tahoe as tahoe
P=ROOT/'tmp/rna_expansion';OUT=ROOT/'reports/rna-expansion-2026-11-12';OUT.mkdir(parents=True,exist_ok=True)
ASSETS=ROOT/'colab/assets/geo24h_20261112';protein=common.protein_snapshot(ASSETS)
report={'date':'2026-11-12','full_cloud_run':False,'online_PubChem_full_run':False,'checks':{}}

def local_download(url,dest):
    name=Path(dest).name
    if 'Broad_LINCS_' in name:
        phase=name.split('_')[0];kind='inst_info' if 'inst_info' in name else 'gene_info';source=P/(phase+'_'+kind+'.txt.gz')
    elif name.startswith('GSM4150378'):
        source=P/('sciplex_pData.txt.gz' if 'pData' in name else 'sciplex_cells.txt.gz' if 'cell.annotations' in name else 'sciplex_genes.txt.gz')
    elif name.endswith('.parquet'):
        source=P/('tahoe_'+name.split('_',1)[1])
    else:raise ValueError(name)
    assert source.is_file(),source
    return source

def run():
    for mod in [lincs,sci,tahoe]:mod.download=local_download
    for phase in ['GSE70138','GSE92742']:
        obs,genes=lincs.prepare(phase,P,OUT/phase,protein,ASSETS,online=False)
        assert obs.time_h.eq(24).all() and obs.pert_type.isin(['trt_cp','ctl_vehicle','ctl_untrt']).all()
        assert not (obs.cell_key.eq('HEPG2') & obs.cell_line.str.contains('C3',case=False)).any()
        report['checks'][phase]={'candidate_instances':len(obs),'n_controls':int(obs.is_control.sum()),'matching_instances_exact_and_frozen_aliases':int(obs.matches_proteome.sum()),'landmark_genes':int(genes.pr_is_lm.eq(1).sum())}
        del obs
    # Numerical GCTX checks: both orientations, row order, landmark-only, missing IDs.
    for orientation in ['normal','transposed']:
        fpath=P/f'gctx_{orientation}.h5';X=np.arange(20,dtype=np.float32).reshape(5,4)
        with h5py.File(fpath,'w') as f:
            f['0/META/ROW/id']=np.array(['11','12','13','14'],dtype='S')
            f['0/META/COL/id']=np.array(['a','b','c','d','e'],dtype='S')
            f['0/DATA/0/matrix']=X if orientation=='normal' else X.T
        obs=pd.DataFrame({'inst_id':['e','b','missing']},index=pd.Index(['r1','r2','r3'],name='rna_id'))
        genes=pd.DataFrame({'pr_gene_id':[11,12,13,14],'pr_is_lm':[1,0,1,0]})
        x,o,v,m=lincs.extract_gctx(fpath,obs,genes,batch=1)
        assert np.array_equal(x,X[[1,4]][:,[0,2]]) and o.index.tolist()==['r2','r1'] and len(m)==1
    report['checks']['gctx_two_orientations']='pass'
    obs,genes,lookup,ncells,selected=sci.prepare(P,OUT/'sciplex',protein,ASSETS,online=False)
    assert len(selected)==344862 and obs.loc[~obs.is_control,'rna_drug'].nunique()==188
    assert obs.replicate.nunique()==2 and obs.time_h.eq(24).all()
    report['checks']['sciplex_metadata']={'selected_cells':len(selected),'source_cells':ncells,'pseudobulk_wells':len(obs),'n_controls':int(obs.is_control.sum()),'n_drugs':188,'matched_wells_exact_and_frozen_aliases':int(obs.matches_proteome.sum())}
    # Synthetic triplets demonstrate 1-based indexing, summation and exclusion.
    path=P/'small_counts.tsv.gz'
    with gzip.open(path,'wt') as f:f.write('1\t1\t2\n2\t2\t3\n1\t3\t4\n2\t4\t9\n')
    X,totals,complete,rows=sci.stream_counts(path,np.array([0,1,0,-1]),2,4,2,chunksize=2)
    assert np.array_equal(X.toarray(),[[6,0],[0,3]]) and totals.tolist()==[2,3,4,9] and complete
    _,_,complete,_=sci.stream_counts(path,np.array([0,1,0,-1]),2,4,2,chunksize=2,max_chunks=1);assert not complete
    report['checks']['sciplex_chunk_sum_and_partial_marker']='pass'
    # Download just a real prefix (not the full matrix), and compare complete cells with author UMI.
    prefix=P/'sciplex_real_prefix.tsv.gz'
    if not prefix.exists():
        with common.SESSION.get(sci.BASE_URL+sci.FILES['matrix'],stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with gzip.GzipFile(fileobj=r.raw) as g,gzip.open(prefix,'wb') as out:
                for _ in range(100000):out.write(g.readline())
    xp,totals,_,rows=sci.stream_counts(prefix,lookup,len(genes),ncells,len(obs),chunksize=20000)
    prefixmax=int(pd.read_csv(prefix,sep='\t',header=None,usecols=[1])[1].max())-1
    checked=selected.loc[selected.source_cell_index.lt(prefixmax)].copy()
    checked['matrix_umi']=totals[checked.source_cell_index.to_numpy()]
    assert checked.matrix_umi.eq(checked['n.umi']).all(), '真实源三列表与 pData UMI 不一致'
    report['checks']['sciplex_real_prefix']={'triplets':rows,'complete_selected_cells_checked':len(checked),'source_umi_equal':True,'whole_matrix_run':False}
    print('sci real prefix checked',len(checked),flush=True)
    targets=tahoe.prepare(OUT/'tahoe_fixture',P/'tahoe_scratch',protein,ASSETS,online=False)
    assert set(targets.cell_line_id)=={'CVCL_1098'} and targets.cell_key.eq('HEPG2C3A').all()
    assert not targets.loc[targets.rna_drug.str.contains('Trametinib'),'is_control'].any()
    report['checks']['tahoe_metadata']={'candidate_conditions':len(targets),'candidate_drugs':int(targets.loc[~targets.is_control,'rna_drug'].nunique()),'controls':int(targets.is_control.sum()),'actual_expression_coverage_not_yet_confirmed':True}
    tahoe.genes_meta=tahoe.genes_meta.sort_values('token_id').reset_index(drop=True)
    tahoe.token_to_col={int(t):i for i,t in enumerate(tahoe.genes_meta.token_id)};tahoe.n_genes=len(tahoe.genes_meta)
    import pyarrow.parquet as pq
    records=pq.read_table(ROOT/'tmp/paper_check/tahoe_first_group.parquet').to_pylist()
    X=tahoe.rows_to_csr(records)
    assert X.shape[0]==len(records) and (X.data>=0).all()
    assert int(X.sum())==sum(sum(r['expressions']) for r in records)
    failed=False
    try:tahoe.clean_counts([1,3],[-3,1])
    except ValueError:failed=True
    assert failed
    report['checks']['tahoe_real_expression_block']={'rows':len(records),'genes':X.shape[1],'sum_counts':int(X.sum()),'strict_CLS_validation':True}
    # Exercise the actual new shard/checkpoint/merge pipeline with a local real source block.
    # A second unscanned source entry makes this explicitly partial, never full Tahoe coverage.
    tahoe.prepare(OUT/'tahoe_pipeline_fixture',P/'tahoe_finish_scratch',protein,ASSETS,online=False,max_shards=1,workers=1)
    fixture=ROOT/'tmp/paper_check/tahoe_first_group.parquet'
    tahoe.HTTPRange=lambda url,size:fixture.open('rb')
    item={'path':'data/fixture.parquet','size':fixture.stat().st_size,
          'groups':[{'row_group':i} for i in range(pq.ParquetFile(fixture).num_row_groups)]}
    tahoe.plans=[item];tahoe.shards=[item,{'path':'data/not_scanned.parquet'}];tahoe.run_shards=[item];tahoe.index_errors=[]
    tahoe.run_extraction();summary=tahoe.finish(protein,ASSETS)
    assert summary and not summary['complete'] and not (tahoe.OUT/'COMPLETE.json').exists()
    prior=tahoe.valid_done(item);assert prior and prior['n_cells']>0
    report['checks']['tahoe_real_block_end_to_end']={'n_cells':prior['n_cells'],'pseudobulk_rows':summary['n_samples'],
        'checkpoint_hash_verified':True,'partial_not_complete':True}
    # Actual five-metadata snapshot and a tiny numerical export exercise.
    o=pd.DataFrame({'cell_line':['MCF7','MCF7'],'is_control':[False,True],'rna_drug':['a','DMSO'],'plate':['p','p']},index=pd.Index(['a','b'],name='rna_id'))
    v=pd.DataFrame(index=pd.Index(['g1','g2'],name='gene_id'))
    common.export_matrix(sparse.csr_matrix([[1,2],[3,4]]),o,v,OUT/'export_fixture',{'fixture':True},write_csv=True)
    a=ad.read_h5ad(OUT/'export_fixture/expression.h5ad');assert np.array_equal(a.X.toarray(),[[1,2],[3,4]])
    assert pd.read_csv(OUT/'export_fixture/expression.csv.gz',index_col=0).index.tolist()==['a','b']
    report['checks']['h5ad_npz_csv_export']='pass'
    import nbformat, ast, base64
    for notebook in ['lincs_full_24h_expansion_drive.ipynb','sciplex3_mcf7_24h_expansion_drive.ipynb','tahoe_hepg2c3a_24h_hs578t_audit_drive.ipynb']:
        nb=nbformat.read(ROOT/'colab'/notebook,as_version=4);nbformat.validate(nb)
        for cell in nb.cells:
            if cell.cell_type!='code' or cell.source.startswith('%'):continue
            compile(cell.source,notebook,'exec')
            if 'PAYLOAD = ' in cell.source:
                tree=ast.parse(cell.source)
                payload=next(ast.literal_eval(node.value) for node in tree.body if isinstance(node,ast.Assign) and any(isinstance(x,ast.Name) and x.id=='PAYLOAD' for x in node.targets))
                for relative,rec in payload.items():
                    data=gzip.decompress(base64.b64decode(rec['data']))
                    assert common.hashlib.sha256(data).hexdigest()==rec['sha256']
                    if relative.endswith('.py'):assert data==(ROOT/'script'/relative).read_bytes()
        report['checks'][notebook]='schema, code compile, embedded module equality and hashes passed'
    common.atomic_json(OUT/'validation.json',report)
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':run()
