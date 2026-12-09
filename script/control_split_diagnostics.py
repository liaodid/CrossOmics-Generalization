"""Split source controls into disjoint halves; evaluate both orientations."""
import sys
from run_control_diagnostics import *
sys.path.append(str(ROOT/'tmp/rna24_deps'))

def controls(cohort,s,features,out):
    rng=np.random.default_rng(20261120);rows={};vectors={};audit=[]
    if cohort=='task1_c3a':
        import h5py
        f=h5py.File(DATA/cohort/'source/expression.h5ad');xx=f['X'];ptr=xx['indptr'][()];p=int(xx.attrs['shape'][1])
        def raw(i):
            lo,hi=int(ptr[i]),int(ptr[i+1]);return np.bincount(xx['indices'][lo:hi],weights=xx['data'][lo:hi],minlength=p)
        def avg(ix):
            count=np.stack([raw(i) for i in ix]).sum(0);return np.log1p(count*10000/count.sum())[features]
        rows={r.control_pool:list(map(int,r.control_source_row_indices.split(';'))) for r in s.drop_duplicates('control_pool').itertuples()}
    else:
        from prepare_expansion_lincs import DiskCSR
        csr=DiskCSR(DATA/cohort/'source/expression.npz',DATA/cohort/'source/csr_cache')
        def avg(ix):return csr.mean(ix)[features].astype(float)
        rows={r['control_pool']:r['matrix_rows'] for r in json.loads((DATA/cohort/'control_matrix_rows.json').read_text(encoding='utf-8')) if r['control_pool'] in set(s.control_pool)}
    c=np.load(DATA/cohort/'ridge_cache/control.npy',mmap_mode='r')
    for pool,ix in sorted(rows.items()):
        assert len(ix)>=2,(pool,'insufficient controls')
        ix=np.array(sorted(ix));rng.shuffle(ix);cut=len(ix)//2;a=ix[:cut];b=ix[cut:];assert not set(a)&set(b)
        va,vb=avg(a),avg(b);combined=avg(ix)
        first=s[s.control_pool.eq(pool)].source_row.iloc[0];np.testing.assert_allclose(combined,c[first,features],atol=1e-6,rtol=1e-6)
        vectors[pool]=(va,vb);audit.append(dict(control_pool=pool,A_source_rows=a.tolist(),B_source_rows=b.tolist(),half_mse=float(np.mean((va-vb)**2)),half_pearson=float(np.corrcoef(va,vb)[0,1])))
    if cohort=='task1_c3a':f.close()
    js(out/'control_partition.json',audit)
    a=np.stack([vectors[v][0] for v in s.control_pool]);b=np.stack([vectors[v][1] for v in s.control_pool]);np.savez(out/'control_halves.npz',A=a,B=b,source_feature_indices=features)
    return a,b

def run_halves(cohort,base='original'):
    seed=20261120;old=OLD/cohort/f'seed_{seed}' if base=='original' else OUT/cohort/f'pool_holdout_{seed}';s=pd.read_csv(old/'splits.csv');prep=np.load(old/'preprocessing.npz')
    target=prep['target_indices'];state=prep['state_features'];features=np.unique(np.r_[target,state]);tm=np.searchsorted(features,target);sm=np.searchsorted(features,state)
    prefix='' if base=='original' else 'pool_'
    parent=OUT/cohort/f'{prefix}split_controls';parent.mkdir(parents=True,exist_ok=True);a,b=controls(cohort,s,features,parent)
    t=np.load(DATA/cohort/'ridge_cache/treated.npy',mmap_mode='r');treated=np.asarray(t[np.ix_(s.source_row.to_numpy(),target)],float);tr=np.flatnonzero(s.split.eq('train'))
    for orientation,inp,other in [('A',a,b),('B',b,a)]:
        xx=inp[:,sm];mu=xx[tr].mean(0);sd=xx[tr].std(0);sd=np.where(sd>1e-6,sd,1);x=((xx-mu)/sd).astype(np.float32)
        for target_kind,ref in [('shared',inp),('disjoint',other)]:
            protocol=f'{prefix}controls_{orientation}_{target_kind}';out=OUT/cohort/f'{protocol}_{seed}';out.mkdir(parents=True,exist_ok=True)
            y=(treated-ref[:,tm]).astype(np.float32);np.save(out/'design.npy',x);np.save(out/'delta.npy',y)
            np.savez(out/'preprocessing.npz',state_features=state,target_indices=target,xmean=mu,xstd=sd,state_columns=np.arange(len(state)),source_rows=s.source_row.to_numpy())
            js(out/'input_reference.json',{'target_panel':base+' training-selected targets fixed for all half comparisons','input_half':orientation,'target_control_half':orientation if target_kind=='shared' else ('B' if orientation=='A' else 'A'),'source_halves':str(parent),'warning':'disjoint source measurements do not prove biological independence; halving controls increases measurement noise'})
            evaluate(cohort,seed,protocol,s,x,y,np.arange(len(state)),out,ordinary=False,block=False)
            gc.collect()
    # Cross-plate repeated nominal conditions; descriptive, never filters model rows.
    baseline=np.load(DATA/cohort/'ridge_cache/control.npy',mmap_mode='r');delta=treated-np.asarray(baseline[np.ix_(s.source_row.to_numpy(),target)],float)
    pairs=[]
    for key,sub in s.groupby(['cell','drug','dose','time_h']):
        ix=sub.index.to_numpy()
        if len(ix)<2:continue
        local=delta[ix];centered=local-local.mean(1,keepdims=True);norm=np.linalg.norm(centered,axis=1)
        normalized=np.divide(centered,norm[:,None],out=np.zeros_like(centered),where=norm[:,None]>0)
        correlation=normalized@normalized.T
        ids=sub.sample_id.to_numpy();pools=sub.control_pool.to_numpy()
        for j in range(len(ix)):
            for k in range(j):
                if pools[j]==pools[k]:continue
                pairs.append(dict(cell=key[0],drug=key[1],dose=key[2],sample_a=ids[j],sample_b=ids[k],delta_pearson=float(correlation[j,k]) if norm[j]>0 and norm[k]>0 else None))
    pd.DataFrame(pairs,columns=['cell','drug','dose','sample_a','sample_b','delta_pearson']).to_csv(parent/'cross_pool_repeated_conditions.csv',index=False)
    js(parent/'verification.json',{'passed':True,'n_pools':s.control_pool.nunique(),'n_control_disjoint_orientations':2,'source_pool_means_reconstructed':True,'n_cross_pool_condition_pairs':len(pairs),'median_pair_delta_pearson':float(np.median([v['delta_pearson'] for v in pairs])) if pairs else None,'note':'descriptive only; pairwise records not independent biological replicate counts'})

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');p.add_argument('--base',default='original',choices=['original','pool_holdout']);a=p.parse_args();run_halves(a.cohort,a.base)
