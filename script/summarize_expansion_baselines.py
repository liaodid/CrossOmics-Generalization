"""Summarize completed, independently verified expansion runs only."""
from pathlib import Path
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1];REPORT=ROOT/'reports/perturbation-expansion-2026-11-22'
COHORTS=['task1_c3a','task1_lincs_i','task1_lincs_ii','task3_hepg2']

def main():
    rows=[];checks=[];configs=[]
    for cohort in COHORTS:
        for seed in [20261120,20261121,20261122]:
            out=REPORT/cohort/f'seed_{seed}'
            if not (out/'metrics_summary.json').exists():continue
            v=json.loads((out/'verification.json').read_text());assert v['passed']
            config=json.loads((out/'config.json').read_text());configs.append(config);checks.append(v)
            metrics=json.loads((out/'metrics_summary.json').read_text())
            for split in ['validation','test']:
                for name,score in metrics[split].items():
                    rows.append(dict(cohort=cohort,seed=seed,split=split,model=name,n_targets=config['n_targets'],**score))
    frame=pd.DataFrame(rows);frame.to_csv(REPORT/'all_metrics.csv',index=False,encoding='utf-8-sig')
    (REPORT/'verified_runs.json').write_text(json.dumps({'configs':configs,'verifications':checks},indent=2),encoding='utf-8')
    r=frame[(frame.split=='test')&(frame.model=='ridge')]
    print(r[['cohort','seed','n_conditions','n_drugs','n_targets','macro_drug_delta_mse','median_drug_delta_pearson',
        'relative_mse_reduction_vs_cell_mean_delta','relative_mse_reduction_vs_state_only_ridge']].to_string(index=False))
    columns=['macro_drug_delta_mse','median_drug_delta_pearson','relative_mse_reduction_vs_cell_mean_delta','relative_mse_reduction_vs_state_only_ridge']
    r.groupby('cohort')[columns].agg(['mean','min','max']).to_csv(REPORT/'three_seed_sensitivity.csv',encoding='utf-8-sig')

if __name__=='__main__':main()
