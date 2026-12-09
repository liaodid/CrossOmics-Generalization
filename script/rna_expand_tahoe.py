"""Tahoe extraction setup and read-only audit of an earlier HS578T run."""
from rna_expansion_common import *
import ast, threading, bisect, tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed, wait, FIRST_COMPLETED
from datetime import datetime, timezone
import pyarrow as pa
import pyarrow.parquet as pq
from tqdm.auto import tqdm
from contextlib import contextmanager

_network_bar=None
_network_lock=threading.Lock()

@contextmanager
def network_progress(description):
    """Actual HTTP response bytes, including metadata. Source subset total is unknown."""
    global _network_bar
    if _network_bar is not None:raise RuntimeError('已有读取进度任务；等待旧任务结束后再运行')
    with byte_progress(None,description+' 实际 HTTP 读取') as bar:
        _network_bar=bar
        try:yield bar
        finally:
            _network_bar=None
            print(f'{description}：本轮实际读取 {bar.n/1024**3:.3f} GiB；缓存读取不计入网络流量。',flush=True)

REPO='tahoebio/Tahoe-100M'
REVISION='349e2a55f5538a3e73b32a06c6bdd8e9e87011e8'
_sessions=threading.local()
def http_session():
    if not hasattr(_sessions,'value'):
        s=requests.Session();s.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
        _sessions.value=s
    return _sessions.value
session=http_session()
def source_url(path):return f'https://huggingface.co/datasets/{REPO}/resolve/{REVISION}/{path}'
def save_csv(df,name):df.to_csv(OUT/name,index=False,encoding='utf-8-sig')

def audit_previous(oldbase,destination):
    """Never alter old files; distinguish unavailable checkpoints from failed extraction."""
    oldbase=Path(oldbase);destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    result={'oldbase':str(oldbase),'exists':oldbase.exists(),'complete_verified':False,'notes':[]}
    if not oldbase.exists():
        result['notes'].append('旧 Drive 目录未找到；请修改 OLD_BASE。未核验不等于失败。')
        atomic_json(destination/'hs578t_audit.json',result);return result
    oldout=oldbase/'results' if (oldbase/'results').exists() else oldbase
    summaryfile=oldout/'summary.json'
    previous=json.loads(summaryfile.read_text(encoding='utf8')) if summaryfile.exists() else {}
    result['previous_summary']=previous
    matrixpath=oldout/'pseudobulk_raw_counts.h5ad'
    if not matrixpath.exists():matrixpath=oldout/'expression.h5ad'
    if matrixpath.exists():
        a=ad.read_h5ad(matrixpath);v=a.X.data if sparse.issparse(a.X) else a.X
        result['matrix_shape']=list(a.shape);result['nonnegative_integer_counts']=bool(np.isfinite(v).all() and (v>=0).all() and np.equal(v,np.floor(v)).all())
        result['unique_ids']=bool(a.obs_names.is_unique and a.var_names.is_unique)
        result['cell_lines']=sorted(a.obs.cell_line_id.astype(str).unique()) if 'cell_line_id' in a.obs else []
        result['n_cells']=int(a.obs.n_cells.sum()) if 'n_cells' in a.obs else None
        result['only_HS578T']=result['cell_lines']==['CVCL_0332']
        result['time_24h']=bool(a.obs.time_h_from_paper.eq(24).all()) if 'time_h_from_paper' in a.obs else None
        result['matrix_sha256']=sha256(matrixpath)
        if 'n_cells' in a.obs: a.obs.loc[a.obs.n_cells.lt(20)].to_csv(destination/'old_low_cell_groups.csv')
        if 'alignment_role' in a.obs and {'cell_line_id','plate'}<=set(a.obs):
            t=a.obs.loc[a.obs.alignment_role.eq('matched_drug')];c=a.obs.loc[a.obs.alignment_role.eq('plate_control')]
            cp=t[['cell_line_id','plate']].merge(c[['cell_line_id','plate']].drop_duplicates().assign(control_present=True),how='left')
            result['treated_groups_missing_plate_controls']=int(cp.control_present.isna().sum())
    scope=previous.get('scope','');checkpoint=oldbase/'checkpoints'/scope
    marks=list(checkpoint.glob('*.done.json')) if scope and checkpoint.exists() else []
    partdir=oldout/('parts_'+scope);errors=[];expected=[];zero=0
    for mark in marks:
        item=json.loads(mark.read_text(encoding='utf8'));zero+=int(item.get('n_cells',0)==0)
        for rec in item.get('files',[]):
            expected.append(rec['name']);p=partdir/rec['name']
            if not p.exists():errors.append({'file':str(p),'error':'missing'})
            elif sha256(p)!=rec['sha256']:errors.append({'file':str(p),'error':'hash_mismatch'})
    result.update(checkpoint_count=len(marks),zero_hit_checkpoints=zero,expected_part_files=len(expected),part_errors=len(errors))
    if not marks:result['notes'].append('没有旧 checkpoint，不能仅凭文件数量确认全扫描；零命中分片可以不产生表达文件。')
    result['complete_verified']=bool(previous.get('complete') and marks and not errors and result.get('nonnegative_integer_counts') and result.get('unique_ids') and result.get('only_HS578T') and result.get('time_24h') and len(marks)==previous.get('completed_candidate_shards') and result.get('n_cells')==previous.get('selected_cells'))
    pd.DataFrame(errors,columns=['file','error']).to_csv(destination/'old_checkpoint_errors.csv',index=False)
    atomic_json(destination/'hs578t_audit.json',result);return result

def prepare(base,scratch,protein,assets,online=True,include_hs578t=False,matched_only=False,
            max_shards=None,workers=3,save_single_cell=False):
    global BASE,RAW,OUT,LOCAL_SCRATCH,MAX_SHARDS,INDEX_WORKERS,EXTRACT_WORKERS,SAVE_SINGLE_CELL
    global cells_meta,drugs_meta,samples_meta,genes_meta,cellmap,targets,target_keys,target_samples,selected_plates,SCOPE,WORK,INDEX,PARTS
    BASE=Path(base);RAW=BASE/'raw';OUT=BASE/'results';LOCAL_SCRATCH=Path(scratch)
    MAX_SHARDS=max_shards;INDEX_WORKERS=4;EXTRACT_WORKERS=workers;SAVE_SINGLE_CELL=save_single_cell
    for p in [BASE,RAW,OUT,LOCAL_SCRATCH]:p.mkdir(parents=True,exist_ok=True)
    def fetch(name):return pd.read_parquet(download(source_url('metadata/'+name+'.parquet'),RAW/(REVISION+'_'+name+'.parquet')))
    cells_meta=fetch('cell_line_metadata');drugs_meta=fetch('drug_metadata');samples_meta=fetch('sample_metadata');genes_meta=fetch('gene_metadata')
    cellmap=cells_meta[['cell_name','Cell_ID_Cellosaur']].drop_duplicates();assert cellmap.Cell_ID_Cellosaur.is_unique
    selected_ids=['CVCL_1098']+(['CVCL_0332'] if include_hs578t else [])
    selectedcells=cellmap.loc[cellmap.Cell_ID_Cellosaur.isin(selected_ids)].copy()
    assert len(selectedcells)==len(selected_ids)
    assert samples_meta['sample'].is_unique
    rows=[]
    for _,r in samples_meta.iterrows():
        cond=ast.literal_eval(r.drugname_drugconc)
        if len(cond)!=1:continue
        drug,dose,unit=cond[0]
        if str(drug).strip()!=str(r.drug).strip():raise ValueError('药物注释不一致')
        rows.append({**r.to_dict(),'dose':float(dose),'dose_unit':unit,'is_control':str(drug).strip()=='DMSO_TF'})
    samples_meta=pd.DataFrame(rows)
    samples_meta['dose_uM']=np.where(samples_meta.dose_unit.eq('uM'),samples_meta.dose,np.nan)
    targets=samples_meta.merge(selectedcells,how='cross').rename(columns={'Cell_ID_Cellosaur':'cell_line_id','cell_name':'cell_line','drug':'rna_drug'})
    targets['time_h']=24;targets['time_evidence']='Tahoe primary screen protocol, study-level 24 h; sample table has no per-row time'
    targets.index=pd.Index(targets['sample']+'__'+targets.cell_line_id,name='rna_id')
    relevant=protein.loc[protein.cell_key.isin(targets.cell_line.map(cell_key))]
    links,review=drug_links(targets.loc[~targets.is_control,'rna_drug'],relevant,assets,RAW,online)
    targets,pairs=annotate(targets,protein,links)
    if matched_only:
        active=set(zip(targets.loc[targets.matches_proteome,'cell_line_id'],targets.loc[targets.matches_proteome,'plate']))
        mask=np.array([(c,p) in active for c,p in zip(targets.cell_line_id,targets.plate)])
        targets=targets.loc[targets.matches_proteome | (targets.is_control & mask)].copy()
    targets['alignment_role']=np.where(targets.is_control,'plate_control',np.where(targets.matches_proteome,'matched_drug','rna_training_drug'))
    links.to_csv(OUT/'drug_match_evidence.csv',index=False);review.to_csv(OUT/'drug_review.csv',index=False)
    pairs.to_csv(OUT/'candidate_condition_links.csv.gz',index=False)
    targets.reset_index().to_csv(OUT/'target_sample_cells.csv',index=False)
    target_keys=set(zip(targets['sample'],targets.cell_line_id));target_samples=sorted(set(targets['sample']));selected_plates=set(targets.plate)
    assert target_keys
    scope={'repo':REPO,'revision':REVISION,'targets':sorted([list(k) for k in target_keys]),'save_single_cell':SAVE_SINGLE_CELL,
        'parser':'five-proteome-expansion-v1-strict-cls','protein_sha256':sha256(Path(assets)/'proteome_samples_24h.csv.gz')}
    SCOPE=hashlib.sha256(json.dumps(scope,sort_keys=True).encode()).hexdigest()[:16]
    WORK=BASE/'checkpoints'/SCOPE;INDEX=BASE/'footer_index'/REVISION;PARTS=OUT/('parts_'+SCOPE)
    for p in [WORK,INDEX,PARTS]:p.mkdir(parents=True,exist_ok=True)
    atomic_json(WORK/'config.json',scope);atomic_json(OUT/'scan_status.json',{'scope':SCOPE,'complete':False,'status':'prepared'})
    (OUT/'COMPLETE.json').unlink(missing_ok=True)
    print('候选细胞系:',selectedcells.to_dict('records'),'；目标条件:',len(targets),'；实际覆盖需扫描表达后确认。')
    return targets


class HTTPRange(io.RawIOBase):
    def __init__(self,url,size):
        self.url,self.size,self.pos=url,int(size),0
        self.cache=[]
        self.download_url=url
        self.reuse_download_url=True
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,offset,whence=0):
        self.pos=offset if whence==0 else (self.pos if whence==1 else self.size)+offset
        if self.pos<0:raise ValueError('Negative seek')
        return self.pos
    def read(self,n=-1):
        if globals().get('_EXTRACTION_STOP') is not None and _EXTRACTION_STOP.is_set():
            raise InterruptedError('提取已中断')
        n=min(self.size-self.pos,n if n>=0 else self.size-self.pos)
        if n<=0:return b''
        for start,data in reversed(self.cache):
            if start<=self.pos and self.pos+n<=start+len(data):
                result=data[self.pos-start:self.pos-start+n];self.pos+=len(result);return result
        start=(self.pos//65536)*65536 if n<=131072 else self.pos
        end=min(self.size-1,((self.pos+n+65535)//65536)*65536-1) if n<=131072 else self.pos+n-1
        wanted=f'bytes {start}-{end}/{self.size}'
        target=self.download_url if self.reuse_download_url else self.url
        for attempt in range(2):
            with http_session().get(target,headers={'Range':f'bytes={start}-{end}'},
                                    stream=True,timeout=(15,60)) as r:
                # 某些 CDN 的签名仅适用于原始范围；此时退回 resolve 地址。
                if target!=self.url and (r.status_code in [401,403] or
                    (r.status_code in [200,206] and r.headers.get('Content-Range')!=wanted)):
                    self.reuse_download_url=False;self.download_url=self.url;target=self.url
                    continue
                if r.status_code!=206:raise IOError(f'需要 HTTP 206，收到 {r.status_code}；不自动全量下载')
                if r.headers.get('Content-Range')!=wanted:raise IOError('服务器返回了错误的 Range')
                if self.reuse_download_url:self.download_url=r.url
                chunks=[]
                for block in r.iter_content(1024**2):
                    chunks.append(block)
                    with _network_lock:
                        if _network_bar is not None:_network_bar.update(len(block))
                data=b''.join(chunks)
                break
        else:raise IOError('Range 地址刷新失败')
        if len(data)!=end-start+1:raise IOError('不完整的 Range 响应')
        if n<=131072:self.cache=(self.cache+[(start,data)])[-4:]
        result=data[self.pos-start:self.pos-start+n]
        self.pos+=len(result);return result


def plan_shards():
    global shards,run_shards,plans,index_errors
    if globals().get('_EXTRACTION_STOP') is not None:_EXTRACTION_STOP.clear()
    inventory_path=RAW/(REVISION+'_shards.json')
    if inventory_path.exists():shards=json.loads(inventory_path.read_text())
    else:
        url=f'https://huggingface.co/api/datasets/{REPO}/tree/{REVISION}/data?limit=1000'
        shards=[]
        while url:
            r=session.get(url,timeout=90);r.raise_for_status()
            shards.extend({'path':x['path'],'size':x['size']} for x in r.json()
                          if x['type']=='file' and x['path'].endswith('.parquet'))
            url=r.links.get('next',{}).get('url')
        shards=sorted(shards,key=lambda x:x['path'])
        assert shards, '没有找到数据分片'
        atomic_json(inventory_path,shards)
    if MAX_SHARDS is not None:assert isinstance(MAX_SHARDS,int) and MAX_SHARDS>0
    run_shards=shards if MAX_SHARDS is None else shards[:MAX_SHARDS]
    def footer_index(item):
        name=Path(item['path']).stem
        dest=INDEX/(name+'.json')
        if dest.exists():return json.loads(dest.read_text())
        with HTTPRange(source_url(item['path']),item['size']) as remote:
            pf=pq.ParquetFile(remote)
            required={'sample','cell_line_id','plate','genes','expressions','drug','BARCODE_SUB_LIB_ID'}
            assert required<=set(pf.schema_arrow.names), '数据列发生变化'
            groups=[]
            for i in range(pf.num_row_groups):
                rg=pf.metadata.row_group(i);stats={};count_bytes=0
                for j in range(rg.num_columns):
                    col=rg.column(j)
                    if col.path_in_schema in ['sample','plate']:
                        st=col.statistics
                        stats[col.path_in_schema]=[str(st.min),str(st.max)] if st and st.has_min_max else None
                    if col.path_in_schema.startswith(('genes.','expressions.')):count_bytes+=col.total_compressed_size
                groups.append({'row_group':i,'rows':rg.num_rows,'stats':stats,'expression_compressed_bytes':count_bytes})
            result={**item,'rows':pf.metadata.num_rows,'groups':groups}
        atomic_json(dest,result);return result
    def could_contain(bounds,values):
        if bounds is None:return True
        i=bisect.bisect_left(values,bounds[0])
        return i<len(values) and values[i]<=bounds[1]
    plans=[];index_errors=[]
    with ThreadPoolExecutor(max_workers=INDEX_WORKERS) as pool:
        futures={pool.submit(footer_index,x):x for x in run_shards}
        for fut in tqdm(as_completed(futures),total=len(futures),desc='Parquet 索引'):
            item=futures[fut]
            try:
                idx=fut.result()
                keep=[g for g in idx['groups'] if could_contain(g['stats'].get('sample'),target_samples)
                      and could_contain(g['stats'].get('plate'),sorted(selected_plates))]
                if keep:plans.append({**item,'groups':keep})
            except Exception as e:index_errors.append({'path':item['path'],'error':str(e)})
    plans.sort(key=lambda x:x['path'])
    atomic_json(WORK/'plan.json',plans)
    atomic_json(OUT/'index_errors.json',index_errors)
    estimate=sum(g['expression_compressed_bytes'] for x in plans for g in x['groups'])
    print('全部分片:',len(shards),'本轮扫描:',len(run_shards),'候选分片:',len(plans),'索引失败:',len(index_errors))
    print('候选行组表达列读取量上界估计 GB:',round(estimate/1e9,2),'（另有 footer 和元数据流量）')

def clean_counts(tokens,counts):
    tokens=list(tokens);counts=list(counts)
    if len(tokens)!=len(counts):raise ValueError('token 与 count 长度不一致')
    if counts and counts[0]<0:
        if not (int(tokens[0])==1 and counts[0]==-2):raise ValueError('未知负数 sentinel；不自动删除')
        tokens=tokens[1:];counts=counts[1:]
    vals=np.asarray(counts,dtype=np.float64)
    if not np.isfinite(vals).all() or (vals<0).any() or not np.equal(vals,np.floor(vals)).all():
        raise ValueError('不是非负整数原始 counts')
    if any(int(t) not in token_to_col for t in tokens):raise ValueError('遇到未知 gene token')
    return [int(t) for t in tokens],[int(x) for x in counts]
def rows_to_csr(rows):
    data=[];cols=[];indptr=[0]
    for row in rows:
        g,v=clean_counts(row['genes'],row['expressions'])
        row['genes'],row['expressions']=g,v
        data.extend(v);cols.extend(token_to_col[t] for t in g);indptr.append(len(data))
    mat=sparse.csr_matrix((np.asarray(data,dtype=np.int64),np.asarray(cols,dtype=np.int64),np.asarray(indptr,dtype=np.int64)),shape=(len(rows),n_genes))
    mat.sum_duplicates();mat.eliminate_zeros();return mat
def valid_done(item):
    mark=WORK/(Path(item['path']).stem+'.done.json')
    if not mark.exists():return None
    result=json.loads(mark.read_text())
    if result.get('scope')!=SCOPE:return None
    for rec in result['files']:
        p=PARTS/rec['name']
        if not p.exists() or sha256(p)!=rec['sha256']:return None
    return result
def process_shard(item):
    if _EXTRACTION_STOP.is_set():raise InterruptedError('提取已中断')
    prior=valid_done(item)
    if prior is not None:return prior
    stem=Path(item['path']).stem;rows=[]
    with HTTPRange(source_url(item['path']),item['size']) as remote:
        pf=pq.ParquetFile(remote)
        for g in item['groups']:
            if _EXTRACTION_STOP.is_set():raise InterruptedError('提取已中断')
            ri=g['row_group']
            meta=pf.read_row_group(ri,columns=['sample','cell_line_id','plate','drug','BARCODE_SUB_LIB_ID'],use_threads=False).to_pandas()
            mask=np.fromiter(((s,c) in target_keys for s,c in zip(meta['sample'],meta.cell_line_id)),dtype=bool,count=len(meta))
            if not mask.any():continue
            expr=pf.read_row_group(ri,columns=['genes','expressions'],use_threads=False)
            table=pa.Table.from_pandas(meta,preserve_index=False)
            table=table.append_column('genes',expr['genes']).append_column('expressions',expr['expressions'])
            selected=table.filter(pa.array(mask)).to_pylist()
            # sample/plate 必须与小型元数据一致，避免跨 plate 对照。
            expected=samples_meta.set_index('sample')['plate'].to_dict()
            assert all(str(r['plate'])==str(expected[r['sample']]) for r in selected)
            rows.extend(selected)
    files_out=[]
    scratch=Path(globals().get('LOCAL_SCRATCH',Path(tempfile.gettempdir())/'tahoe_ptds_scratch'))
    scratch.mkdir(parents=True,exist_ok=True)
    def commit_file(temp,dest):
        if _EXTRACTION_STOP.is_set():raise InterruptedError('提取已中断')
        digest=sha256(temp)
        staged=dest.with_suffix(dest.suffix+'.part')
        shutil.copyfile(temp,staged)
        if sha256(staged)!=digest:raise IOError('Drive 文件复制哈希不一致')
        staged.replace(dest)
        files_out.append({'name':dest.name,'sha256':digest})
        temp.unlink(missing_ok=True)
    group_records=[]
    if rows:
        identifiers=[r['BARCODE_SUB_LIB_ID'] for r in rows]
        assert len(set(identifiers))==len(identifiers), '分片内细胞 ID 重复'
        X=rows_to_csr(rows)
        meta=pd.DataFrame([{k:v for k,v in r.items() if k not in ['genes','expressions']} for r in rows])
        key_cols=['sample','cell_line_id','plate']
        keys=pd.MultiIndex.from_frame(meta[key_cols])
        codes,unique=pd.factorize(keys,sort=True)
        group=sparse.csr_matrix((np.ones(len(rows),dtype=np.int64),(codes,np.arange(len(rows)))),shape=(len(unique),len(rows)))
        pb=group@X
        pbobs=unique.to_frame(index=False);pbobs.columns=key_cols
        pbobs['n_cells']=np.bincount(codes,minlength=len(unique))
        assert int(pb.sum())==int(X.sum())
        for kind in ['npz','csv']:
            dest=PARTS/(stem+'.pb.'+kind)
            temp=scratch/dest.name
            if kind=='npz':sparse.save_npz(temp,pb)
            else:pbobs.to_csv(temp,index=False)
            commit_file(temp,dest)
        # 每个细胞的元数据用于追溯；原始 counts 存在可选 Parquet 分片中。
        dest=PARTS/(stem+'.cells.parquet');temp=scratch/dest.name
        pq.write_table(pa.Table.from_pandas(meta,preserve_index=False),temp,compression='zstd');commit_file(temp,dest)
        if SAVE_SINGLE_CELL:
            dest=PARTS/(stem+'.counts.parquet');temp=scratch/dest.name
            pq.write_table(pa.Table.from_pylist(rows),temp,compression='zstd');commit_file(temp,dest)
        group_records=pbobs.to_dict('records')
    result={'scope':SCOPE,'path':item['path'],'n_cells':len(rows),'files':files_out,'groups':group_records}
    atomic_json(WORK/(stem+'.done.json'),result)
    return result

def extract_concurrently(items,workers):
    assert isinstance(workers,int) and 1<=workers<=8, 'EXTRACT_WORKERS 请设为 1 到 8'
    assert len({x['path'] for x in items})==len(items), '重复分片不能并发写入'
    _EXTRACTION_STOP.clear()
    atomic_json(OUT/'scan_status.json',{'scope':SCOPE,'complete':False,'status':'extracting',
        'extraction_workers':workers,'candidate_shards':len(items)})
    results=[];errors=[];pending={};iterator=iter(items)
    pool=ThreadPoolExecutor(max_workers=workers)
    progress=tqdm(total=len(items),desc=f'提取分片（{workers} 并发，可续跑）',unit='分片',mininterval=5,miniters=1)
    def submit_next():
        item=next(iterator,None)
        if item is not None:pending[pool.submit(process_shard,item)]=item
    try:
        for _ in range(workers):submit_next()
        while pending:
            finished,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in finished:
                item=pending.pop(future)
                try:results.append(future.result())
                except Exception as e:
                    errors.append({'path':item['path'],'error':str(e)})
                    atomic_json(OUT/'extraction_errors.json',errors)
                progress.update(1)
                progress.set_postfix(done=len(results),failed=len(errors),refresh=False)
                submit_next()
    except KeyboardInterrupt:
        _EXTRACTION_STOP.set()
        for future in pending:future.cancel()
        atomic_json(OUT/'scan_status.json',{'scope':SCOPE,'complete':False,'status':'interrupted',
            'completed_in_this_invocation':len(results),'note':'已提交的分片保留；等待提取线程停止后再重跑'})
        print('正在停止请求，请等待提取线程退出后再重跑。',flush=True)
        raise
    finally:
        pool.shutdown(wait=True,cancel_futures=True)
        progress.close()
        if _EXTRACTION_STOP.is_set():print('提取线程已停止，可以重跑本节。',flush=True)
    return sorted(results,key=lambda x:x['path']),errors


def run_extraction():
    global genes_meta,token_to_col,n_genes,_EXTRACTION_STOP,completed,extraction_errors,scan_complete,status
    assert genes_meta.token_id.is_unique and genes_meta.ensembl_id.is_unique
    genes_meta=genes_meta.sort_values('token_id').reset_index(drop=True)
    token_to_col={int(t):i for i,t in enumerate(genes_meta.token_id)}
    n_genes=len(genes_meta)
    _EXTRACTION_STOP=threading.Event()

    print('提取并发数:',globals().get('EXTRACT_WORKERS',4),'；匹配范围与原版一致。')
    completed,extraction_errors=extract_concurrently(plans,globals().get('EXTRACT_WORKERS',4))
    atomic_json(OUT/'extraction_errors.json',extraction_errors)
    scan_complete=len(run_shards)==len(shards) and not index_errors and not extraction_errors and len(completed)==len(plans)
    status={'scope':SCOPE,'complete':False,'scan_complete':scan_complete,
            'status':'extracted_pending_validation' if scan_complete else 'partial',
            'total_source_shards':len(shards),'scanned_shards':len(run_shards),'candidate_shards':len(plans),
            'completed_candidate_shards':len(completed),'index_errors':len(index_errors),'extraction_errors':len(extraction_errors),
            'selected_cells':sum(x['n_cells'] for x in completed),'single_cell_saved':SAVE_SINGLE_CELL,
            'parts_directory':str(PARTS),'revision':REVISION}
    atomic_json(OUT/'scan_status.json',status)
    print(json.dumps(status,ensure_ascii=False,indent=2))

def finish(protein,assets,write_csv=False):
    groups=[pd.DataFrame(x['groups']) for x in completed if x['groups']]
    if not groups:
        atomic_json(OUT/'PARTIAL.json',{'complete':False,'scan_complete':bool(scan_complete),'note':'没有目标细胞；检查错误表、数据版本和目标细胞实际覆盖。'})
        return
    keys=['sample','cell_line_id','plate']
    obs=pd.concat(groups,ignore_index=True).groupby(keys,as_index=False,sort=True).n_cells.sum()
    destinations={tuple(r):i for i,r in enumerate(obs[keys].itertuples(index=False,name=None))}
    X=sparse.csr_matrix((len(obs),n_genes),dtype=np.int64);cell_ids=set();part_total=0
    for part in tqdm(completed,desc='合并并校验'):
        if not part['n_cells']:continue
        stem=Path(part['path']).stem;pobs=pd.read_csv(PARTS/(stem+'.pb.csv'));pX=sparse.load_npz(PARTS/(stem+'.pb.npz'))
        rows=[destinations[tuple(r)] for r in pobs[keys].itertuples(index=False,name=None)]
        W=sparse.csr_matrix((np.ones(len(rows),dtype=np.int64),(rows,np.arange(len(rows)))),shape=(len(obs),len(rows)))
        X=X+W@pX;part_total+=int(pX.sum())
        ids=pq.read_table(PARTS/(stem+'.cells.parquet'),columns=['BARCODE_SUB_LIB_ID']).column(0).to_pylist()
        if len(set(ids))!=len(ids) or any(x in cell_ids for x in ids):raise ValueError('分片内或跨分片细胞 ID 重复')
        cell_ids.update(ids)
    assert int(X.sum())==part_total and int(obs.n_cells.sum())==len(cell_ids)==status['selected_cells']
    obs=obs.merge(targets.reset_index(),on=keys,how='left',validate='one_to_one').set_index('rna_id')
    assert obs.alignment_role.notna().all()
    obs['low_cell_count']=obs.n_cells.lt(20);obs['total_umi']=np.asarray(X.sum(axis=1)).ravel()
    obs['genes_detected']=np.asarray((X>0).sum(axis=1)).ravel()
    var=genes_meta.set_index('ensembl_id').copy();var.index.name='gene_id'
    control_candidates(obs,['cell_key','plate'],OUT)
    actual=targets.reset_index()[['rna_id','sample','cell_line_id','plate']].merge(obs.reset_index()[['rna_id','n_cells']],on='rna_id',how='left')
    actual['coverage_status']=np.where(actual.n_cells.notna(),'observed','not_observed_after_full_scan' if scan_complete else 'not_observed_in_partial_scan')
    actual.to_csv(OUT/'condition_coverage.csv',index=False)
    candidate=pd.read_csv(OUT/'candidate_condition_links.csv.gz')
    candidate.loc[candidate.rna_id.isin(obs.index)].to_csv(OUT/'condition_links.csv.gz',index=False)
    status.update(complete=bool(scan_complete),validation_passed=True,status='complete' if scan_complete else 'partial')
    atomic_json(OUT/'scan_status.json',status)
    summary=export_matrix(X,obs,var,OUT,{**status,'dataset':'Tahoe-100M','scale':'raw summed UMI counts; token 1 / count -2 CLS removed',
        'grouping':'sample + cell_line_id + plate; experimental wells retained',
        'time_evidence':'primary screen protocol 24 h (study-level, not a sample table time column)',
        'n_actual_drugs':int(obs.loc[~obs.is_control,'rna_drug'].nunique()),
        'actual_cells':sorted(obs.cell_line.unique().tolist()),'scope_directory':str(PARTS)},complete=scan_complete,write_csv=write_csv)
    atomic_json(OUT/'summary.json',summary)
    return summary
