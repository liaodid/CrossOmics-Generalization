"""LINCS Level 3 extraction; metadata and expression are separate operations."""
from rna_expansion_common import *
import h5py

SOURCES={
 'GSE70138':{'base':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/',
 'date':'_2017-03-06','matrix':'GSE70138_Broad_LINCS_Level3_INF_mlr12k_n345976x12328_2017-03-06.gctx.gz','n':345976,'download_gib_approx':13},
 'GSE92742':{'base':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/',
 'date':'','matrix':'GSE92742_Broad_LINCS_Level3_INF_mlr12k_n1319138x12328.gctx.gz','n':1319138,'download_gib_approx':49}}

def prepare(phase,raw,out,protein,assets,online=True,matched_only=False):
    spec=SOURCES[phase];raw=Path(raw);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    def table(kind):
        name=f'{phase}_Broad_LINCS_{kind}{spec["date"]}.txt.gz'
        return pd.read_csv(download(spec['base']+name,raw/name),sep='\t',low_memory=False)
    d=table('inst_info');genes=table('gene_info')
    d['cell_key']=d.cell_id.map(cell_key)
    requested=set(protein.cell_key)|{'MCF10A','BT20','HS578T','MCF7','MDAMB231','SKBR3','HEPG2'}
    d=d.loc[d.cell_key.isin(requested) & pd.to_numeric(d.pert_time,errors='coerce').eq(24)
            & d.pert_time_unit.astype(str).str.lower().isin(['h','hr','hours'])
            & d.pert_type.isin(['trt_cp','ctl_vehicle','ctl_untrt'])].copy()
    assert d.inst_id.is_unique
    d['cell_line']=d.cell_id;d['rna_drug']=d.pert_iname;d['is_control']=d.pert_type.ne('trt_cp')
    d['source']=phase;d['time_h']=24
    d['plate']=d['rna_plate'] if 'rna_plate' in d else d['det_plate']
    d['plate_basis']='rna_plate' if 'rna_plate' in d else 'det_plate (detection plate; candidate only)'
    d['dose_uM']=np.where(d.pert_dose_unit.astype(str).str.lower().eq('um'),pd.to_numeric(d.pert_dose,errors='coerce'),np.nan)
    d['dose_uM']=d.dose_uM.mask(d.dose_uM.lt(0))
    d['rna_id']=phase+':'+d.inst_id.astype(str);d=d.set_index('rna_id')
    subsetprotein=protein.loc[protein.cell_key.isin(set(d.cell_key))]
    links,review=drug_links(d.loc[~d.is_control,'rna_drug'],subsetprotein,assets,raw,online)
    d,pairs=annotate(d,protein,links)
    if matched_only:
        plates=set(zip(d.loc[d.matches_proteome,'cell_key'],d.loc[d.matches_proteome,'plate']))
        d=d.loc[d.matches_proteome | (d.is_control & pd.Series([(c,p) in plates for c,p in zip(d.cell_key,d.plate)],index=d.index))]
    links.to_csv(out/'drug_match_evidence.csv',index=False);review.to_csv(out/'drug_review.csv',index=False)
    pairs.to_csv(out/'condition_links.csv.gz',index=False);d.to_csv(out/'candidate_samples.csv.gz')
    coverage=d.groupby(['cell_line','is_control']).agg(n_instances=('inst_id','size'),n_drugs=('rna_drug','nunique')).reset_index()
    coverage.to_csv(out/'cell_coverage.csv',index=False)
    hms=pd.DataFrame({'cell_key':['BT20','HS578T','MCF10A','MCF7','MDAMB231','SKBR3']})
    hms['instances_24h']=hms.cell_key.map(d.groupby('cell_key').size()).fillna(0).astype(int)
    hms['LJP_prefix_instances']=hms.cell_key.map(d.loc[d.inst_id.str.startswith('LJP')].groupby('cell_key').size()).fillna(0).astype(int)
    hms['interpretation']='cell/prefix coverage only; not a certified complete HMS experiment list'
    hms.to_csv(out/'hms_panel_audit.csv',index=False)
    print(phase,'24h 候选:',len(d),'；其中蛋白条件对应:',int(d.matches_proteome.sum()))
    print(coverage.to_string(index=False))
    return d,genes

def obtain_gctx(phase,scratch,existing=None):
    if existing:
        p=Path(existing)
        if not p.is_file():raise FileNotFoundError(p)
        if p.suffix=='.gz':raise ValueError('EXISTING_GCTX 必须是已解压 .gctx')
        return p
    spec=SOURCES[phase];scratch=Path(scratch);scratch.mkdir(parents=True,exist_ok=True)
    dest=scratch/spec['matrix'].removesuffix('.gz');receipt=dest.with_suffix('.ready.json')
    if dest.exists() and receipt.exists():
        r=json.loads(receipt.read_text())
        if r.get('bytes')==dest.stat().st_size and r.get('sha256')==sha256(dest):return dest
    required=int(spec['n']*12328*4*1.15+6*1024**3)
    if shutil.disk_usage(scratch).free<required:raise OSError(f'{phase} 本地至少预留约 {required/1024**3:.1f} GiB；可分阶段运行或提供已有 GCTX 路径')
    url=spec['base']+spec['matrix'];temp=dest.with_suffix('.gctx.part')
    print('开始流式下载并解压：',url,'；约',spec['download_gib_approx'],'GiB 网络流量，不保留压缩副本。')
    # gzip CRC/truncation is checked at EOF. Do not mark an interrupted file ready.
    with SESSION.get(url,stream=True,timeout=(30,180)) as r:
        r.raise_for_status();r.raw.decode_content=False
        total=int(r.headers.get('Content-Length',0)) or None
        if total is None:print('源站未提供压缩文件总大小；不显示百分比或 ETA。',flush=True)
        with byte_progress(total,phase+' 下载压缩字节（同时解压）') as bar:
            with gzip.GzipFile(fileobj=ProgressReader(r.raw,bar)) as g,temp.open('wb') as f:
                shutil.copyfileobj(g,f,length=4*1024**2)
        if total is not None and bar.n!=total:raise IOError('压缩文件下载长度不一致')
    print(phase,'下载/解压结束，开始检查 GCTX 和计算校验值。',flush=True)
    with h5py.File(temp,'r') as f:
        assert len(f['0/META/COL/id'])==spec['n'] and len(f['0/META/ROW/id'])==12328
    temp.replace(dest);atomic_json(receipt,{'url':url,'bytes':dest.stat().st_size,'sha256':sha256(dest)})
    return dest

def extract_gctx(path,obs,genes,landmarks=True,batch=128):
    with h5py.File(path,'r') as f:
        def strings(k):return np.array([x.decode() if isinstance(x,bytes) else str(x) for x in f[k][...]])
        cols=strings('0/META/COL/id');rows=strings('0/META/ROW/id');mat=f['0/DATA/0/matrix']
        assert len(set(cols))==len(cols) and len(set(rows))==len(rows)
        cmap={s:i for i,s in enumerate(cols)}
        missing=obs.loc[~obs.inst_id.isin(cmap)].copy()
        selected=obs.loc[obs.inst_id.isin(cmap)].copy()
        selected['gctx_column_index']=selected.inst_id.map(cmap)
        selected=selected.sort_values('gctx_column_index')
        genes=genes.copy();genes['gene_id']=genes.pr_gene_id.astype(str);genes=genes.set_index('gene_id')
        var=genes.reindex(rows)
        assert var.pr_is_lm.notna().all(),'GCTX gene ID 无法与基因注释对应'
        keep=np.flatnonzero(var.pr_is_lm.eq(1).to_numpy()) if landmarks else np.arange(len(rows))
        var=var.iloc[keep].copy();var['feature_status']=np.where(var.pr_is_lm.eq(1),'measured_landmark','inferred_not_measured')
        X=np.empty((len(selected),len(keep)),dtype=np.float32)
        orientation='samples_by_genes' if mat.shape==(len(cols),len(rows)) else 'genes_by_samples' if mat.shape==(len(rows),len(cols)) else None
        assert orientation,'无法识别 GCTX 方向'
        for start in tqdm(range(0,len(selected),batch),desc='提取 GCTX 表达',unit='批',mininterval=1):
            idx=selected.gctx_column_index.iloc[start:start+batch].to_numpy()
            block=mat[idx,:][:,keep] if orientation=='samples_by_genes' else mat[:,idx][keep,:].T
            X[start:start+len(idx)]=block
        assert np.isfinite(X).all()
    return X,selected,var,missing

def run_phase(phase,obs,genes,base,scratch,existing=None,landmarks=True,write_csv=False,delete_download=True):
    out=Path(base)/'results'/phase;out.mkdir(parents=True,exist_ok=True)
    (out/'COMPLETE.json').unlink(missing_ok=True)
    if not len(obs):raise ValueError('没有候选样本；不下载大型矩阵')
    path=obtain_gctx(phase,scratch,existing)
    X,obs,var,missing=extract_gctx(path,obs,genes,landmarks)
    missing.to_csv(out/'metadata_ids_absent_from_matrix.csv',index=True)
    control_candidates(obs,['source','cell_key','plate'],out)
    summary=export_matrix(X,obs,var,out,{'dataset':phase,'level':'Level 3 normalized expression, not UMI/counts or fold change',
        'feature_scope':'978 measured landmarks' if landmarks else 'measured + inferred; see feature_status',
        'missing_metadata_ids':len(missing),'drug_matching':'cell + verified drug identity; dose not filtered',
        'input_sha256':sha256(path)},complete=len(missing)==0,write_csv=write_csv)
    if delete_download and not existing:
        assert path.resolve().is_relative_to(Path(scratch).resolve())
        path.unlink();path.with_suffix('.ready.json').unlink(missing_ok=True)
    return summary
