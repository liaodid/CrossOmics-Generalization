"""Shared, embedded Colab helpers. No expression download happens on import."""
from pathlib import Path
import json, re, hashlib, shutil, time, gzip, io, os, sys
from urllib.parse import quote
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from scipy import sparse
import anndata as ad
from tqdm.auto import tqdm

def byte_progress(total,description):
    """ETA is available only when the server/file supplies a real total."""
    fmt=None if total else '{desc}: {n_fmt}{unit} [已用 {elapsed}, {rate_fmt}]'
    return tqdm(total=total or None,desc=description,unit='B',unit_scale=True,
                unit_divisor=1024,mininterval=5,miniters=1,dynamic_ncols=True,bar_format=fmt)

class ProgressReader(io.RawIOBase):
    """Count bytes before decompression; caller owns the underlying stream."""
    def __init__(self,raw,bar):self.raw,self.bar=raw,bar
    def readable(self):return True
    def read(self,size=-1):
        block=self.raw.read(size)
        if block:self.bar.update(len(block))
        return block
    def readinto(self,buffer):
        block=self.read(len(buffer));buffer[:len(block)]=block;return len(block)

def copy_progress(source,destination,description):
    with Path(source).open('rb') as src,Path(destination).open('wb') as dest,byte_progress(Path(source).stat().st_size,description) as bar:
        for block in iter(lambda:src.read(4*1024**2),b''):
            dest.write(block);bar.update(len(block))

def sha256(path):
    h=hashlib.sha256()
    size=Path(path).stat().st_size
    with Path(path).open('rb') as f,tqdm(total=size,desc='校验 '+Path(path).name,unit='B',unit_scale=True,
                                      unit_divisor=1024,mininterval=1,disable=size<64*1024**2) as bar:
        for block in iter(lambda:f.read(8*1024**2),b''):h.update(block);bar.update(len(block))
    return h.hexdigest()

def atomic_json(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.part')
    temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=str),encoding='utf-8');temp.replace(path)

SESSION=requests.Session()
SESSION.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))

def download(url,path):
    """Atomic downloads; only reuse files with matching content receipt."""
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    receipt=path.with_suffix(path.suffix+'.receipt.json')
    if path.exists() and receipt.exists():
        r=json.loads(receipt.read_text(encoding='utf8'))
        if r['url']==url and r['sha256']==sha256(path):
            print('复用已校验文件：',path.name,flush=True);return path
    temp=path.with_suffix(path.suffix+'.part')
    print('连接下载源：',path.name,flush=True)
    with SESSION.get(url,stream=True,timeout=(30,180)) as r:
        r.raise_for_status();total=int(r.headers.get('Content-Length',0));written=0
        if not total:print('源站未提供文件大小：显示累计下载量与速度，不推算百分比/剩余时间。',flush=True)
        if total and shutil.disk_usage(path.parent).free < total+2*1024**3:raise OSError('下载目录空间不足')
        with temp.open('wb') as out,byte_progress(total,'下载 '+path.name) as bar:
            for b in r.iter_content(1024**2):out.write(b);written+=len(b);bar.update(len(b))
        if total and written!=total:raise IOError('下载长度不完整')
    temp.replace(path);atomic_json(receipt,{'url':url,'sha256':sha256(path),'bytes':path.stat().st_size})
    print('下载与校验完成：',path.name,flush=True)
    return path

def cell_key(value):
    k=re.sub('[^A-Z0-9]','',str(value).upper())
    # Only established shorthand in the frozen protein sample tables.
    return {'M231':'MDAMB231','M468':'MDAMB468','MDA231':'MDAMB231','MDA468':'MDAMB468'}.get(k,k)

def name_key(value):
    # Retain stereochemical punctuation; case and whitespace only are ignored.
    return re.sub(r'\s+','',str(value).casefold())

def protein_snapshot(asset_dir):
    d=pd.read_csv(Path(asset_dir)/'proteome_samples_24h.csv.gz')
    assert pd.to_numeric(d.time_h).eq(24).all()
    d['cell_key']=d.cell_line.map(cell_key)
    return d

def drug_links(names, protein, assets, cache_dir, online=True):
    """Name/verified salt aliases; optional PubChem unique CID synonyms. No fuzzy matching."""
    names=sorted(set(str(x) for x in names if pd.notna(x)))
    protein_names=sorted(protein.loc[protein.treatment_kind.eq('single'),'drug_raw'].dropna().unique())
    candidates={name_key(n):[] for n in names}
    for n in names:candidates[name_key(n)].append(n)
    aliases=json.loads((Path(assets)/'drug_aliases_verified.json').read_text(encoding='utf8'))
    if isinstance(aliases,dict): aliases=aliases.get('aliases',list(aliases.values()))
    cache_path=Path(cache_dir)/'pubchem_synonyms.json'
    cache=json.loads(cache_path.read_text(encoding='utf8')) if cache_path.exists() else {}
    evidence=[];review=[]
    def add(p,query,basis,url=''):
        for n in candidates.get(name_key(query),[]):evidence.append({'protein_drug':p,'rna_drug':n,'match_basis':basis,'evidence_url':url})
    def get(url):
        if url not in cache:
            r=SESSION.get(url,timeout=40);r.raise_for_status();cache[url]=r.json()
            atomic_json(cache_path,cache);time.sleep(.22)
        return cache[url]
    for drug_index,p in enumerate(protein_names):
        if online and drug_index%10==0:print(f'核查蛋白药物别名 {drug_index+1}/{len(protein_names)}（失败记录到 review，不阻止训练集提取）',flush=True)
        add(p,p,'exact_name_case_whitespace')
        queries={p}
        for a in aliases:
            if not isinstance(a,dict):continue
            if name_key(p) in {name_key(a.get('alias','')),name_key(a.get('parent',''))}:
                for q in [a['alias'],a['parent']]:add(p,q,'verified_PubChem_parent_alias',a.get('parent_relation_source',a.get('source_url','')))
                queries.add(a['parent'])
        if online:
            try:
                query=re.sub(r'\s*\(=#\d+\)','',p).strip()
                url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+quote(query,safe='')+'/cids/JSON'
                cids=get(url)['IdentifierList']['CID']
                if len(cids)!=1:raise ValueError('药名对应多个 CID，保留人工复核')
                parent_url=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids[0]}/cids/JSON?cids_type=parent'
                parents=get(parent_url)['IdentifierList']['CID']
                if len(parents)!=1:raise ValueError('多个 parent CID，不自动接受')
                for cid in sorted(set(cids+parents)):
                    synurl=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON'
                    records=get(synurl)['InformationList']['Information']
                    for rec in records:
                        for syn in rec.get('Synonym',[]):add(p,syn,'PubChem_unique_CID_or_parent_synonym',synurl)
            except Exception as e:review.append({'protein_drug':p,'status':'online_resolution_failed','reason':str(e)})
    links=pd.DataFrame(evidence,columns=['protein_drug','rna_drug','match_basis','evidence_url']).drop_duplicates()
    for p in protein_names:
        if p not in set(links.protein_drug):review.append({'protein_drug':p,'status':'unmatched_not_proof_of_absence','reason':'未获得已核验名称对应'})
    return links,pd.DataFrame(review,columns=['protein_drug','status','reason'])

def annotate(obs,protein,links):
    """Return observation flags and many-to-many condition links, not physical paired specimens."""
    obs=obs.copy();obs['cell_key']=obs.cell_line.map(cell_key)
    p=protein.loc[protein.treatment_kind.eq('single')].copy()
    p=p.merge(links,left_on='drug_raw',right_on='protein_drug',how='inner')
    pairs=obs.loc[~obs.is_control].reset_index().merge(p,on=['cell_key','rna_drug'],how='inner',suffixes=('_rna','_protein'))
    obs['matches_proteome']=obs.index.isin(pairs.rna_id) if len(pairs) else False
    return obs,pairs

def export_matrix(X,obs,var,out,source,complete=True,write_csv=False):
    """Samples x genes; raw counts stay counts, LINCS stays normalized expression."""
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/'COMPLETE.json').unlink(missing_ok=True)
    assert X.shape==(len(obs),len(var)) and obs.index.is_unique and var.index.is_unique
    values=X.data if sparse.issparse(X) else np.asarray(X)
    assert np.isfinite(values).all()
    clean=obs.copy()
    for c in clean:
        if clean[c].dtype==object:clean[c]=clean[c].fillna('').astype(str)
    clean.index=clean.index.astype(str);clean.index.name='rna_id'
    var=var.copy();var.index=var.index.astype(str)
    for c in var:
        if var[c].dtype==object:var[c]=var[c].fillna('').astype(str)
    # Write HDF5 locally, then verify the Drive copy before publishing completion.
    import tempfile
    with tempfile.TemporaryDirectory(prefix='rna_export_') as td:
        local=Path(td)/'expression.h5ad'
        data=ad.AnnData(X=X,obs=clean,var=var);data.uns['provenance']=json.dumps(source,ensure_ascii=False)
        print('正在压缩写出 H5AD；该步骤没有可靠百分比，请等待后续 Drive 复制进度。',flush=True)
        data.write_h5ad(local,compression='gzip')
        dest=out/'expression.h5ad';stage=out/'expression.h5ad.part';copy_progress(local,stage,'复制 H5AD 到输出目录')
        assert sha256(local)==sha256(stage);stage.replace(dest)
    print('正在写出 NPZ、样本表、基因表及校验清单。',flush=True)
    sparse.save_npz(out/'expression.npz',sparse.csr_matrix(X))
    clean.to_csv(out/'samples.csv',encoding='utf-8-sig');var.to_csv(out/'genes.csv',encoding='utf-8-sig')
    if write_csv:
        # Row blocks avoid a second full dense matrix.
        with gzip.open(out/'expression.csv.gz','wt',encoding='utf-8') as f:
            for start in tqdm(range(0,len(obs),256),desc='导出 CSV',unit='批'):
                block=X[start:start+256];block=block.toarray() if sparse.issparse(block) else block
                pd.DataFrame(block,index=clean.index[start:start+256],columns=var.index).to_csv(f,header=start==0)
    summary={**source,'complete':bool(complete),'n_samples':len(obs),'n_genes':len(var),
             'n_controls':int(obs.is_control.sum()),'matrix_axes':'samples x genes',
             'files':{p.name:sha256(p) for p in out.iterdir() if p.is_file() and p.name!='COMPLETE.json'}}
    atomic_json(out/('COMPLETE.json' if complete else 'PARTIAL.json'),summary)
    return summary

def control_candidates(obs,keys,out):
    t=obs.loc[~obs.is_control].reset_index();c=obs.loc[obs.is_control].reset_index()
    pairs=t[['rna_id']+keys].merge(c[['rna_id']+keys],on=keys,how='left',suffixes=('_treated','_control'))
    pairs.to_csv(Path(out)/'control_candidates.csv',index=False,encoding='utf-8-sig')
    pairs.loc[pairs.rna_id_control.isna()].to_csv(Path(out)/'missing_controls.csv',index=False,encoding='utf-8-sig')
    return pairs
