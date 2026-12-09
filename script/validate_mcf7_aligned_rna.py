"""Evaluate post-treatment LINCS RNA as a drug-specific residual for PTDS MCF7."""
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import zipfile

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PACK = ROOT / "output/chemcpa-crossomics-5090-20261126"
PROTEIN = PACK / "data/chemcpa-crossomics-2026-11-26/protein"
ALIGN = ROOT / "results/unipert-g2cp_ptds/results"
RAW = ROOT / "data/perturbation-baselines-2026-11-20/task3"
OUT = ROOT / "reports/mcf7-aligned-rna-pilot"
RUN = "full_20261129_173135"
SEEDS = [20261126, 20261127, 20261128]
N_SHUFFLE = 200
spec = importlib.util.spec_from_file_location("experiment", PACK / "script/chemcpa_crossomics.py")
exp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exp)


def read_alignment(meta):
    pairs = pd.read_csv(ALIGN / "matched_pairs.csv")
    mapping = pairs.set_index("rna_pert_id").ptds_drug
    assert mapping.index.is_unique and mapping.nunique() == 20
    obs = pd.read_csv(ALIGN / "matched_rna_obs.csv")
    assert obs.sig_id.is_unique and obs.rna_row_index.is_unique
    obs = obs.query("pert_type == 'trt_cp' and cell_iname == 'MCF7' and pert_time == 24 and pert_time_unit == 'h' and pert_dose == 10 and pert_dose_unit == 'uM'").copy()
    obs["drug"] = obs.pert_id.map(mapping)
    assert obs.drug.notna().all()
    expmat = pd.read_csv(ALIGN / "matched_rna_expression.csv",index_col="rna_row_index").loc[obs.rna_row_index]
    assert expmat.shape == (200,978) and np.isfinite(expmat.values).all()
    # A shared vehicle vector cancels exactly when we center the drug signatures in each fold.
    vehicle = pd.read_csv(ALIGN / "rna_controls.csv")
    assert len(vehicle) == 1 and vehicle.pert_type.item() == "ctl_vehicle.cns"
    cond = meta.query("cell == 'MCF7' and time_h == 24 and dose == 10 and drug_type == 'single'").copy()
    cond = cond[cond.drug.isin(mapping)].sort_values("drug")
    assert len(cond) == cond.drug_group.nunique() == cond.drug.nunique() == 20
    assert cond.control_sample_ids.nunique() == 1
    proteomics = pd.read_csv(ALIGN / "matched_ptds_samples.csv")
    proteomics = proteomics.query("Cell_Line == 'MCF7' and Pert_Time == 24 and Pert_Does1 == 10 and Drug_Type == 'single'")
    for row in cond.itertuples():
        samples = proteomics.loc[proteomics.Pert_Name1 == row.drug, "Sample_ID"]
        assert set(samples) == set(row.treated_sample_ids.split(";"))
    expmat.index = obs.drug
    signatures = expmat.groupby(level=0).mean().loc[cond.drug]
    good = obs.qc_pass.eq(1).values
    qc = expmat.loc[good].groupby(level=0).mean().reindex(cond.drug)
    manifest = cond[["sample_id","drug","drug_group","split","control_pool","treated_sample_ids","control_sample_ids","n_replicates"]].copy()
    manifest["rna_signatures"] = cond.drug.map(obs.drug.value_counts())
    manifest["rna_qc_pass"] = cond.drug.map(obs.loc[good,"drug"].value_counts()).fillna(0).astype(int)
    manifest.to_csv(OUT/"aligned_conditions.csv",index=False)
    return cond,signatures.values,qc.values


def inputs(a,idx):
    state = exp.Standardizer().fit(a["state"][idx]).transform(a["state"])
    chem = exp.Standardizer().fit(a["chemical"][idx]).transform(a["chemical"])
    return [state,np.zeros((len(state),256),np.float32),chem,a["dose"]]


def clean_baseline(torch,up,a,meta,cond):
    # Entire aligned drug groups are excluded across all cell lines, including early stopping.
    remaining = ~meta.drug_group.isin(cond.drug_group)
    tr = np.flatnonzero(remaining & (meta.split=="train"))
    va = np.flatnonzero(remaining & (meta.split=="validation"))
    assert set(meta.drug_group.iloc[np.r_[tr,va]]).isdisjoint(cond.drug_group)
    raw = np.load(RAW/"arrays.npz")
    rawmeta = pd.read_csv(RAW/"samples.csv").set_index("sample_id")
    rows = rawmeta.index.get_indexer(meta.sample_id)
    assert min(rows) >= 0
    control,treated = raw["control"][rows],raw["treated"][rows]
    feature = pd.read_csv(RAW/"features.csv")
    np.testing.assert_array_equal(raw["feature_ids"].astype(str),feature.feature_id.astype(str))
    delta = treated-control
    valid = np.isfinite(delta[tr]).all(0) & ~feature.gene_name.fillna("").str.startswith("ENSBTAP").values
    variance = np.zeros(delta.shape[1])
    observed = np.isfinite(delta[tr]).any(0)
    variance[observed] = np.nanvar(delta[tr][:, observed],axis=0)
    target = np.flatnonzero(valid & (variance>1e-8))
    target = target[np.argsort(-variance[target],kind="stable")[:2000]]
    extra = np.flatnonzero(feature.gene_name.isin(exp.NATURE20) & (np.isfinite(delta[tr]).mean(0)>=.30) & (variance>1e-8))
    panel = np.r_[target,np.setdiff1d(extra,target)]
    feature.iloc[panel].assign(primary=np.arange(len(panel))<len(target)).to_csv(OUT/"isolated_target_panel.csv",index=False)
    y = delta[:,panel]; scale = exp.Standardizer().fit(y[tr]).std
    x = inputs(a,tr)
    predictions = []
    for seed in SEEDS:
        torch.manual_seed(seed)
        model = exp.make_response(torch,up,x[0].shape[1],256,x[2].shape[1],len(panel),"single")
        _,pred,hist=exp.fit(torch,model,x,y/scale,tr,va,meta.drug_group.values,200,"cpu",seed,scale,len(target))
        predictions.append((pred[cond.index]*scale)[:,:len(target)])
        print("isolated baseline",seed,"epochs",len(hist),flush=True)
    print("background",len(tr),len(va),meta.drug_group.iloc[tr].nunique(),meta.drug_group.iloc[va].nunique(),"targets",len(target),flush=True)
    return np.array(predictions),delta[cond.index][:,target]


def original_baseline(torch,up,a,meta,cond):
    prefix=RUN+"/protein/drug_holdout/"
    archive=ROOT/"reports/chemcpa-crossomics-2026-11-26"/(RUN+".zip")
    preds=[]
    with zipfile.ZipFile(archive) as z:
        pp=np.load(io.BytesIO(z.read(prefix+"preprocessing.npz")))
        state=np.nan_to_num((a["state"]-pp["state_mean"])/pp["state_std"])
        chem=(a["chemical"]-pp["chemical_mean"])/pp["chemical_std"]
        x=[state,np.zeros((len(meta),256),np.float32),chem,a["dose"]]
        for seed in SEEDS:
            folder=prefix+f"seed_{seed}/"
            model=exp.make_response(torch,up,state.shape[1],256,chem.shape[1],a["delta"].shape[1],"single")
            model.load_state_dict(torch.load(io.BytesIO(z.read(folder+"single.pt")),map_location="cpu",weights_only=True))
            model.eval()
            with torch.no_grad():
                p=model(*[torch.tensor(v[cond.index]) for v in x]).numpy()*pp["response_std"]
            ref=np.load(io.BytesIO(z.read(folder+"test_predictions.npz")))
            ti=cond.index[cond.split=="test"]
            loc=pd.Index(ref["test_indices"]).get_indexer(ti); assert (loc>=0).all()
            np.testing.assert_allclose(p[cond.split=="test"],ref["single"][loc],atol=2e-5,rtol=2e-5)
            preds.append(p[:,:331])
    return np.array(preds),a["delta"][cond.index,:331]


def evaluate(label,x,y,base,cond,folds):
    # A includes the mean residual, so B cannot gain simply by correcting an MCF7-wide bias.
    records=[]; predictions=[]; shuffle_drug=[]
    for test,train in folds:
        assert test not in train and len(set(cond.drug_group.iloc[train]))==len(train)
        ref = base[:,test]; residual=y[None,train,:]-base[:,train,:]
        valid_rows=np.isfinite(residual[0]).T
        paths={"original":ref.copy(),"calibrated":ref.copy(),"rna":ref.copy()}
        shuffled=np.repeat(ref[None,:,:],N_SHUFFLE,axis=0)
        rng=np.random.default_rng(20261129+int(test))
        # Derange training drug assignments only. Never use held-out RNA or protein to fit the head.
        perms=[]
        while len(perms)<N_SHUFFLE:
            p=rng.permutation(len(train))
            if (p!=np.arange(len(train))).all():perms.append(p)
        perms=np.asarray(perms)
        # For missing labels, permute features before selecting observed training rows.
        for pattern in np.unique(valid_rows,axis=0):
            cols=np.flatnonzero((valid_rows==pattern).all(1))
            subset=np.flatnonzero(pattern)
            if len(subset)<2:continue
            r=residual[:,subset][:,:,cols]
            avg=r.mean(1); centered=r-avg[:,None,:]
            paths["calibrated"][:,cols]+=avg
            def weights(xx):
                xc=xx-xx.mean(0)
                k=xc@xc.T
                scale=np.trace(k)/len(k)
                if scale<=1e-12:return np.zeros(len(k))
                return np.linalg.solve(k+scale*np.eye(len(k)),xc@(x[test]-xx.mean(0)))
            w=weights(x[train[subset]])
            paths["rna"][:,cols]+=avg+np.einsum("d,sdp->sp",w,centered)
            if pattern.all():
                ws=w[perms]
                # With permuted feature rows the coefficient vector follows the same permutation.
            else:
                ws=np.array([weights(x[train[perm[subset]]]) for perm in perms])
            shuffled[:,:,cols]+=avg[None,:,:]+np.einsum("kd,sdp->ksp",ws,centered)
        truth=y[test]
        for model,pred in paths.items():
            for seed,err in zip(SEEDS,np.nanmean((pred-truth)**2,axis=1)):
                records.append((label,cond.drug.iloc[test],seed,model,err))
        null_errors=np.nanmean((shuffled-truth)**2,axis=2)
        for seed,err in zip(SEEDS,null_errors.mean(0)):
            records.append((label,cond.drug.iloc[test],seed,"shuffled",err))
        shuffle_drug.append(null_errors.mean(1))
        predictions.append([paths[k] for k in paths])
    test_idx=[i for i,_ in folds]
    pred=np.array(predictions) # drug x model x seed x target
    np.savez_compressed(OUT/f"{label}_predictions.npz",truth=y[test_idx],pred=pred,models=list(paths),drugs=cond.drug.iloc[test_idx].to_numpy(str),seeds=SEEDS)
    frame=pd.DataFrame(records,columns=["protocol","drug","seed","model","mse"])
    wide=frame.groupby(["drug","model"]).mse.mean().unstack()
    summary={"n":len(wide),"mse":wide.mean().to_dict(),"wins_vs_calibrated":int((wide.rna<wide.calibrated).sum()),"wins_vs_shuffled":int((wide.rna<wide.shuffled).sum())}
    # For each pair fit one shared head with both test drugs removed. The
    # target-wise mean-residual offset then cancels in the predicted difference.
    pair_records=[]
    for pos,(i,train_i) in enumerate(folds):
        for j,train_j in folds[:pos]:
            train=np.intersect1d(train_i,train_j)
            assert i not in train and j not in train
            residual=y[None,train,:]-base[:,train,:]
            masks=np.isfinite(residual[0]).T
            d0=base[:,i]-base[:,j]
            d1=d0.copy()
            for mask in np.unique(masks,axis=0):
                idx=train[mask]
                if len(idx)<2:continue
                cols=np.flatnonzero((masks==mask).all(1))
                xc=x[idx]-x[idx].mean(0)
                k=xc@xc.T
                scale=np.trace(k)/len(k)
                if scale<=1e-12:continue
                w=np.linalg.solve(k+scale*np.eye(len(k)),xc@(x[i]-x[j]))
                resid=residual[:,mask][:,:,cols]
                d1[:,cols]+=np.einsum("d,sdp->sp",w,resid-resid.mean(1,keepdims=True))
            truth_diff=y[i]-y[j]
            for model,pdiff in [("original",d0),("calibrated",d0),("rna",d1)]:
                dot=np.nansum(pdiff*truth_diff,axis=1)
                hits=(dot>0)+.5*(dot==0)
                mse=np.nanmean((pdiff-truth_diff)**2,axis=1)
                pair_records.extend((cond.drug.iloc[i],cond.drug.iloc[j],model,seed,hit,err)
                                    for seed,hit,err in zip(SEEDS,hits,mse))
    pairs=pd.DataFrame(pair_records,columns=["drug_a","drug_b","model","seed","correct","contrast_mse"])
    pairs.to_csv(OUT/f"{label}_drug_pairs.csv",index=False)
    summary["pair_match_and_mse"]=pairs.groupby("model")[["correct","contrast_mse"]].mean().T.to_dict("list")
    return frame,summary


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    meta=pd.read_csv(PROTEIN/"samples.csv")
    a=np.load(PROTEIN/"prepared.npz");cond,x,qc=read_alignment(meta)
    torch,up=exp.torch_setup("cpu"); torch.set_num_threads(3)
    frames=[]; summaries={}
    base,y=original_baseline(torch,up,a,meta,cond)
    folds=[(i,np.flatnonzero(cond.split=="train")) for i in np.flatnonzero(cond.split=="test")]
    f,s=evaluate("original_weights_4",x,y,base,cond,folds);frames.append(f);summaries["original_weights_4"]=s
    base,y=clean_baseline(torch,up,a,meta,cond)
    for label,features in [("leave_drug_out_20",x),("qc_pass_only",qc)]:
        valid=np.flatnonzero(np.isfinite(features).all(1))
        folds=[(i,valid[valid!=i]) for i in valid]
        f,s=evaluate(label,features,y,base,cond,folds);frames.append(f);summaries[label]=s
    pd.concat(frames).to_csv(OUT/"per_drug_mse.csv",index=False)
    (OUT/"summary.json").write_text(json.dumps(summaries,indent=2),encoding="utf-8")
    print(json.dumps(summaries,indent=2))

if __name__=="__main__":
    main()
