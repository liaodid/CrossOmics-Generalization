"""Stream original sci-Plex3 triplets into well-level pseudobulk."""
from rna_expansion_common import *
BASE_URL='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4150nnn/GSM4150378/suppl/'
PREFIX='GSM4150378_sciPlex3_A549_MCF7_K562_screen_'
FILES={'pdata':'GSM4150378_sciPlex3_pData.txt.gz','cells':PREFIX+'cell.annotations.txt.gz',
       'genes':PREFIX+'gene.annotations.txt.gz','matrix':PREFIX+'UMI.count.matrix.gz'}

def prepare(raw,out,protein,assets,online=True,matched_only=False):
    raw=Path(raw);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    paths={k:download(BASE_URL+v,raw/v) for k,v in FILES.items() if k!='matrix'}
    d=pd.read_csv(paths['pdata'],sep=r'\s+',low_memory=False)
    ids=pd.read_csv(paths['cells'],sep='\t',header=None,names=['cell','sample'])
    genes=pd.read_csv(paths['genes'],sep=r'\s+')
    assert d.cell.is_unique and not ids.duplicated(['cell','sample']).any()
    # Join source column order explicitly; never assume pData row order.
    ids['source_cell_index']=np.arange(len(ids))
    d=ids.merge(d,on=['cell','sample'],how='left',validate='one_to_one',indicator=True)
    assert d['_merge'].eq('both').all(),'原始矩阵列的细胞注释不完整'
    d=d.loc[d.cell_type.eq('MCF7') & pd.to_numeric(d.time_point,errors='coerce').eq(24)].copy()
    d['is_control']=d.vehicle.astype(str).str.lower().eq('true')
    assert d.vehicle.astype(str).str.lower().isin(['true','false']).all()
    assert d.loc[d.is_control,'product_name'].eq('Vehicle').all()
    d['cell_line']='MCF7';d['rna_drug']=d.product_name;d['time_h']=24
    d['dose_uM']=pd.to_numeric(d.dose)/1000;d['dose_source_unit']='nM'
    d['plate']=d.culture_plate;d['qval_pass']=d.qval_W.le(.05)&d.qval_P.le(.05)
    # No additional cell filtering in extraction; flags permit later, pre-specified sensitivity analysis.
    links,review=drug_links(d.loc[~d.is_control,'rna_drug'],protein.loc[protein.cell_key.eq('MCF7')],assets,raw,online)
    groups=['cell_line','plate','replicate','Combo','rna_drug','dose_uM','time_h','is_control']
    assert d[groups].notna().all().all()
    obs=d.groupby(groups,sort=True,dropna=False).agg(n_cells=('cell','size'),
        median_source_umi=('n.umi','median'),qval_pass_fraction=('qval_pass','mean')).reset_index()
    obs.index=pd.Index([f'sciplex3_pb_{i:05d}' for i in range(len(obs))],name='rna_id')
    obs,pairs=annotate(obs,protein,links)
    if matched_only:
        plates=set(obs.loc[obs.matches_proteome,'plate'])
        obs=obs.loc[obs.matches_proteome | (obs.is_control & obs.plate.isin(plates))].copy()
    obs['low_cell_count']=obs.n_cells.lt(20)
    obs['pb_index']=np.arange(len(obs));obs['control_type']=np.where(obs.is_control,'vehicle','')
    d=d.merge(obs.reset_index()[groups+['rna_id','pb_index']],on=groups,how='inner',validate='many_to_one')
    lookup=np.full(len(ids),-1,dtype=np.int32);lookup[d.source_cell_index.to_numpy()]=d.pb_index.to_numpy()
    genes=genes.set_index('id');genes.index.name='gene_id';assert genes.index.is_unique
    links.to_csv(out/'drug_match_evidence.csv',index=False);review.to_csv(out/'drug_review.csv',index=False)
    pairs.to_csv(out/'condition_links.csv.gz',index=False)
    d.drop(columns=['_merge']).to_parquet(out/'selected_cells.parquet',index=False)
    obs.to_csv(out/'candidate_samples.csv');genes.to_csv(out/'candidate_genes.csv')
    print('MCF7 24h 细胞:',len(d),'；原实验孔/重复 pseudobulk:',len(obs),'；处理药物:',obs.loc[~obs.is_control,'rna_drug'].nunique())
    return obs,genes,lookup,len(ids),d

def stream_counts(path,lookup,n_genes,n_cells,n_groups,chunksize=1000000,max_chunks=None):
    matrix=sparse.csr_matrix((n_groups,n_genes),dtype=np.int64)
    cell_totals=np.zeros(n_cells,dtype=np.int64);nrows=0;complete=True
    # File has three tab-separated 1-based indices: gene, cell, UMI count. No header.
    print('开始扫描本地 gzip 计数文件；此处进度是已读取压缩字节，不是重新下载。',flush=True)
    with Path(path).open('rb') as source,byte_progress(Path(path).stat().st_size,'扫描 gzip / 汇总 pseudobulk') as bar,\
         gzip.GzipFile(fileobj=ProgressReader(source,bar)) as decoded,\
         pd.read_csv(decoded,sep='\t',header=None,names=['gene','cell','count'],dtype=np.int64,chunksize=chunksize) as reader:
        for k,part in enumerate(reader):
            if max_chunks is not None and k>=max_chunks:complete=False;break
            g=part.gene.to_numpy()-1;c=part.cell.to_numpy()-1;v=part['count'].to_numpy()
            assert ((g>=0)&(g<n_genes)).all() and ((c>=0)&(c<n_cells)).all() and (v>=0).all()
            np.add.at(cell_totals,c,v)
            pb=lookup[c];hit=pb>=0
            matrix+=sparse.coo_matrix((v[hit],(pb[hit],g[hit])),shape=matrix.shape).tocsr()
            nrows+=len(part)
            bar.set_postfix(triplets=nrows,refresh=False)
    print('计数扫描结束：',nrows,'条记录；全量：',complete,flush=True)
    return matrix,cell_totals,complete,nrows

def run(obs,genes,lookup,n_cells,selected,raw,out,write_csv=False,max_chunks=None):
    out=Path(out);(out/'COMPLETE.json').unlink(missing_ok=True)
    path=download(BASE_URL+FILES['matrix'],Path(raw)/FILES['matrix'])
    X,totals,complete,nrows=stream_counts(path,lookup,len(genes),n_cells,len(obs),max_chunks=max_chunks)
    selected=selected.copy();selected['matrix_umi']=totals[selected.source_cell_index.to_numpy()]
    selected['source_umi_equal']=selected.matrix_umi.eq(selected['n.umi'])
    selected.drop(columns=['_merge'],errors='ignore').to_parquet(out/'selected_cells.parquet',index=False)
    assert int(X.sum())==int(selected.matrix_umi.sum()),'pseudobulk 计数不守恒'
    obs=obs.copy();obs['total_umi']=np.asarray(X.sum(axis=1)).ravel();obs['genes_detected']=np.asarray((X>0).sum(axis=1)).ravel()
    control_candidates(obs,['cell_key','plate','replicate'],out)
    return export_matrix(X,obs,genes,out,{'dataset':'GSM4150378 sci-Plex3','scale':'raw summed UMI counts',
        'grouping':'cell_line + culture_plate + replicate + Combo (well) + drug + dose + time + control',
        'source_matrix_sha256':sha256(path),'triplets_processed':nrows,'selected_cells':len(selected),
        'source_umi_mismatches':int((~selected.source_umi_equal).sum()),
        'qc':'additional cell filtering disabled; qval flags, UMI and low_cell_count retained; biological replicate preserved',
        'time_evidence':'pData.time_point == 24; GEO sample protocol'},complete=complete,write_csv=write_csv)
