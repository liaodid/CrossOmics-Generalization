"""Recalculate basal translation and within-pool drug contrasts from the saved 5090 run."""
import io
import zipfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = (HERE.parents[1] / 'output/chemcpa-crossomics-5090-20261126/data'
        / 'chemcpa-crossomics-2026-11-26')
RUN = 'full_20261129_173135'
SEEDS = (20261126, 20261127, 20261128)
MODES = ('state_only', 'single', 'capacity', 'cross', 'shuffled')


def read_arrays(archive, entry):
    return np.load(io.BytesIO(archive.read(entry)), allow_pickle=False)


def translation(archive, arm):
    panel = pd.read_csv(DATA / arm / 'auxiliary_panel.csv')
    correlations, model_errors, shuffled_errors = [], [], []
    for seed in SEEDS:
        prefix = f'{RUN}/{arm}/drug_holdout/seed_{seed}/translator_'
        with read_arrays(archive, prefix + 'cross_predictions.npz') as arrays:
            truth, predict = arrays['truth'], arrays['prediction']
        with read_arrays(archive, prefix + 'shuffled_predictions.npz') as arrays:
            np.testing.assert_equal(truth, arrays['truth'])
            shuffled_errors.append(np.nanmean((truth - arrays['prediction']) ** 2, axis=0))
        base_error = np.nanmean(truth ** 2, axis=0)  # zero is each training feature's mean
        model_errors.append(np.nanmean((truth - predict) ** 2, axis=0))
        correlations.append(pd.DataFrame(truth).corrwith(pd.DataFrame(predict)).values)
    panel['n_observed_test'] = np.isfinite(truth).sum(axis=0)
    panel['mean_predictor_mse'] = base_error
    panel['model_mse'] = np.mean(model_errors, axis=0)
    panel['shuffled_mse'] = np.mean(shuffled_errors, axis=0)
    panel['relative_error_reduction'] = 1 - panel.model_mse / base_error
    panel['heldout_pearson'] = np.mean(correlations, axis=0)
    print(arm, 'improved / total', (panel.model_mse < base_error).sum(), len(panel),
          'correlation quartiles', panel.heldout_pearson.quantile([.25,.5,.75]).values,
          'n range', panel.n_observed_test.min(), panel.n_observed_test.max())
    if arm == 'rna':
        panel.to_csv(HERE / 'ProCan_256个基础蛋白复核.csv', index=False, encoding='utf-8-sig')


def contrast(archive):
    prefix = f'{RUN}/protein/drug_holdout/'
    meta = pd.read_csv(io.BytesIO(archive.read(prefix + 'splits.csv')))
    test_indices = np.flatnonzero(meta.evaluation_split == 'test')
    meta = meta.iloc[test_indices].reset_index(drop=True)
    panel = pd.read_csv(DATA / 'protein/target_panel.csv').primary_panel.to_numpy()
    assert len(meta) == 274 and sum(panel) == 331
    with np.load(DATA / 'protein/prepared.npz') as arrays:
        states = arrays['state'][test_indices]
        actual = arrays['delta'][test_indices][:, panel]
    all_pairs, pools = [], []
    for pool, group in meta.groupby('control_pool'):
        assert len(np.unique(states[group.index], axis=0)) == 1
        assert group.control_sample_ids.nunique() == group.dose.nunique() == group.time_h.nunique() == 1
        assert group.drug_group.is_unique
        for i, j in combinations(group.index, 2):
            all_pairs.append((i, j))
            pools.append(pool)
    i,j = np.asarray(all_pairs).T
    pair_ids = [tuple(sorted((a,b))) for a,b in zip(meta.drug_group[i],meta.drug_group[j])]
    print('conditions / pools / distinct drug pairs / comparisons:',len(meta),len(set(pools)),len(set(pair_ids)),len(i))
    truth = actual[i].astype(float) - actual[j]
    mask = np.isfinite(truth)
    assert mask.any(axis=1).all()
    observed_magnitude = np.nanmean(truth**2, axis=1)
    rows = []
    for seed in SEEDS:
        with read_arrays(archive, prefix + f'seed_{seed}/test_predictions.npz') as arrays:
            np.testing.assert_equal(arrays['truth'][:,panel],actual)
            np.testing.assert_array_equal(arrays['test_indices'],test_indices)
            for mode in MODES:
                pred = arrays[mode][:, panel].astype(float)
                diff = pred[i] - pred[j]
                if mode == 'state_only':
                    assert np.max(np.abs(diff)) < 1e-5
                    diff = np.zeros_like(diff)  # remove tiny batch-dependent floating point differences
                error = np.nanmean((diff-truth)**2,axis=1)
                # Positive dot product means measured and predicted profiles are closer with correct labels.
                dot = np.nansum(diff*truth,axis=1)
                matched = (dot > 0).astype(float) + .5*(dot == 0)
                rows.append(pd.DataFrame(dict(seed=seed,model=mode,control_pool=pools,
                    drug_a=meta.drug[i].values,drug_b=meta.drug[j].values,
                    n_observed=mask.sum(axis=1),paired_correct=matched,
                    contrast_mse=error,zero_contrast_mse=observed_magnitude)))
    frame = pd.concat(rows,ignore_index=True)
    stats = ['paired_correct','contrast_mse','zero_contrast_mse']
    pool = frame.groupby(['seed','model','control_pool'])[stats].mean()
    pool.to_csv(HERE / '蛋白药物对比_逐池结果.csv',encoding='utf-8-sig')
    per_seed = pool.groupby(['model','seed']).mean()
    result = per_seed.groupby('model').mean()
    result['gain'] = 1 - result.contrast_mse / result.zero_contrast_mse
    print(result.to_string()); print(per_seed.to_string())
    print('SENSITIVITY',frame.groupby('model')[stats].mean().to_string())
    print('observed targets per pair',mask.sum(1).min(),mask.sum(1).max())
    w = pool.groupby(['model','control_pool']).mean().contrast_mse.unstack(0)
    print('cross better than single pools', (w.cross < w.single).sum(),len(w))


if __name__ == '__main__':
    with zipfile.ZipFile(HERE / (RUN + '.zip')) as archive:
        for direction in ['rna', 'protein']:
            translation(archive,direction)
        contrast(archive)
