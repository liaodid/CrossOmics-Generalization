# Task 1 and task 3 linear perturbation baselines

Goal: run local CPU baselines for control RNA + drug -> treated RNA and control protein + drug -> treated protein; retain completed task2 outputs.
Spec: user requests remaining baselines and explicitly retains previously prioritized datasets.
Architecture: separate preparation for sciPlex3 MCF7 and Tahoe HS578T RNA, PTDS single-drug24h protein; shared residual Ridge evaluator. Dedicated new scripts/data/reports, no original data edits.

- [x] Prepare RNA: raw pseudobulks, >=30cells, sameplate/time vehicle, library normalization1e4 then log1p; preserve controls and provenance. Time-matched controls are not true0h.
- [x] Prepare PTDS: single-drug24h, samecell/time/Machine/arm controls. Stream raw XLSX, preserve missing mask, inspect scale, aggregate replicates transparently. Machine is not biological batch.
- [x] Resolve chemical descriptors from genuine local structures or invariant author drug descriptors. No random embeddings; no expression-derived drug features. Audit mapping/exclusions.
- [x] Split by drug identity, fixed main seed20261120, all repeats/doses/cells of a drug in one split. Add two prespecified seeds if inexpensive. Select features and alpha only with training/validation data.
- [x] Fit residual Ridge: treated = control + predicted change. Compare no-change, training mean delta and cell-conditional mean delta. Primary masked delta MSE/MAE and per-condition delta correlation, macro-averaged by drug. Absolute expression metrics supplemental.
- [x] Verify saved predictions, masks and split boundaries; independent code review; Chinese report with selected targets and scope limits.

Rulings: independent preparer agents under dispatching-parallel-agents skill. No commits/push. Feature and target coverage decisions follow schema QC before viewing test outcomes. New local experiments, not exact State or ProteinTalks reproduction.

Completion: 3 cohorts x 3 fixed seeds trained on CPU. All 9 persisted prediction audits and 3 behavioral tests passed. sciPlex3: 1011 wells / 127 drug labels / 126 available-structure groups; Tahoe: 87 conditions / 27 labels / 26 groups; PTDS: 1380 conditions / 63 labels / 62 fingerprint groups / 18 culture labels. PTDS primary comparator is cell-conditional mean delta.

Review correction: source ENSEMBL generic labels include 8 distinct ENSBTAP bovine proteins. Annotation-based exclusion applied to both target and state eligibility, without using outcomes. All 3 PTDS seeds rerun unchanged otherwise; pre-correction outputs archived in task3_before_species_filter. Final main target panel 331 proteins. This is known-bovine exclusion, not a comprehensive species audit. Main relative MSE gains over primary average-effect baseline: sciPlex3 21.76%, Tahoe -3.28%, PTDS 21.27%.

Deliverables: reports/perturbation-baselines-2026-11-20/任务一与任务三_基线结果报告.txt, all_test_metrics.csv, ridge_three_seed_sensitivity.csv, verification.json; each cohort/seed contains model, splits, targets, predictions and metrics. Task2 retained unchanged.
