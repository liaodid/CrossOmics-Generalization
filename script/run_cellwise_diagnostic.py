"""Cell-specific ordinary/state Ridge, retaining original global drug holdout."""
from run_control_diagnostics import *

def run(cohort):
    seed=20261120;base=OLD/cohort/f'seed_{seed}';s=pd.read_csv(base/'splits.csv');x=np.load(base/'design.npy',mmap_mode='r');y=np.load(base/'delta.npy',mmap_mode='r');sc=np.load(base/'preprocessing.npz')['state_columns'];out=OUT/cohort/'cellwise_20261120';out.mkdir(parents=True,exist_ok=True)
    test=np.flatnonzero(s.split.eq('test'));lookup={int(v):i for i,v in enumerate(test)};preds={name:np.zeros((len(test),y.shape[1])) for name in ['cellwise_state','cellwise_ordinary']};configs=[];grid=[]
    for cell,sub in s.groupby('cell'):
        tr=sub.index[sub.split.eq('train')].to_numpy();va=sub.index[sub.split.eq('validation')].to_numpy();te=sub.index[sub.split.eq('test')].to_numpy()
        assert len(tr) and len(va) and len(te)
        for name in preds:
            design=x if name=='cellwise_ordinary' else np.asarray(x[:,sc]);best=None
            for a,b,inter in ridge_models(design,y,ALPHAS,rows=tr):
                score=stats(np.asarray(y[va],float),np.asarray(design[va],float)@b+inter,s.drug_group.iloc[va])[0]['mse'];grid.append(dict(cell=cell,model=name,alpha=a,validation_mse=score))
                if best is None or score<best[0]:best=(score,a,b.copy(),inter.copy())
            score,a,b,inter=best;prediction=np.asarray(design[te],float)@b+inter;preds[name][[lookup[int(v)] for v in te]]=prediction
            xx=np.asarray(design[tr],float);yy=np.asarray(y[tr],float);err=xx@b+inter-yy;res=xx.T@err+a*b;relative=float(np.linalg.norm(res)/max(1,np.linalg.norm(xx.T@yy)))
            assert relative<1e-5 and np.max(abs(err.mean(0)))<1e-6
            np.savez(out/f'{cell}_{name}_model.npz',coefficient=b,intercept=inter,alpha=a)
            configs.append(dict(cell=cell,model=name,alpha=a,validation_mse=score,train=len(tr),validation=len(va),test=len(te),equation_residual=relative))
            print(cohort,cell,name,'done',flush=True)
    metrics={}
    for name,pred in preds.items():
        metrics[name],df=stats(np.asarray(y[test],float),pred,s.drug_group.iloc[test]);df.to_csv(out/f'{name}_test_metrics.csv',index=False);np.save(out/f'{name}_test_prediction.npy',pred.astype(np.float32))
    pd.DataFrame(grid).to_csv(out/'validation_grid.csv',index=False)
    js(out/'cellwise_summary.json',{'cohort':cohort,'seed':seed,'passed':True,'models':metrics,'per_cell_models':configs,'protocol':'original drug splits and original training-selected/scaled input/targets; coefficients and alpha separately fitted per cell; exploratory single split'})

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cohort');a=p.parse_args();run(a.cohort)
