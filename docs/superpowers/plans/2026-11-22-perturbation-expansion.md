# Perturbation expansion implementation plan

> Execute inline with independent preparation agents; preserve previous experiments.

**Goal:** Implement user-authorized Task1/Task3 data expansion, matched controls and QC, rerun Ridge and append verified results to the existing weekly record.

**Architecture:** Separate source cohorts because counts, L1000, and MS intensity scales/control protocols differ. Preparers own C3A, HepG2/HSP90, and LINCS files. Root owns shared runner, tests, independent verification and weekly report. Source raw data and 2026-11-20 results remain intact.

**Tech stack:** Bundled Python, numpy/pandas, local scipy/h5py/RDKit, source manifests and Drive tools when necessary. No GPU required for bounded Ridge linear algebra.

**Spec:** User request plus weekly record section 6.10 and reports/data-expansion-audit-2026-11-22/*.json. No new task2 experiments.

- [x] C3A: locate/download actual matrix, verify hashes/metadata, >=30 cells, same-plate 24h vehicle, raw count aggregation then log1p CPM1e4; real Morgan descriptors; independent preparation verification.
- [x] HepG2: exclude RedMix/no batch control and unknown drugs/QC/DFO; positive intensity log2, zeros missing, matched batch DMSO; aggregate replicates; exact local chemistry; preserve observed labels and source provenance.
- [x] HSP90: restore observed masks, aggregate biological repeats, verify dose/control and drug chemistry. Two drugs cannot support ordinary unseen-drug train/validation/test. Do not fabricate a third group or labels; use only a scientifically defensible supplemental protocol or document the unmet requirement.
- [x] LINCS: acquire actual selected matrices; preserve source-specific scale, control solvent and plate provenance; separate phases. No expression-free training claims. Report unresolved detector-vs-culture plate limits.
- [x] Root runner: tests comparing primal/dual Ridge, correct intercept and feature-only ablation; support the smaller linear system; train-only target/input selection, drug-group splits, three fixed seeds, real missing-label masks. No test-driven tuning.
- [x] Independent reconstruction of predictions/statistics and split isolation, source preparation verification, fresh review.
- [x] Append actual retained/excluded samples, features, split sizes, metrics, limitations and source paths to existing weekly MD; do not replace older results or infer expansion benefit from different test sets.

Fixed seeds: 20261120, 20261121, 20261122. Alpha grid: .1,1,10,100,1000,10000,100000. Main comparisons: no-change and training equal-drug mean/cell mean; add control-only Ridge if feasible to distinguish state and drug contributions. Only annotate improvement on each cohort's heldout groups, not as evidence that pooling helped.

Data: data/perturbation-expansion-2026-11-22/. Results: reports/perturbation-expansion-2026-11-22/. No commits/push or source deletion. Acquisition failures must be reported concretely after safe alternatives are attempted.

Completed on 2026-11-22: C3A 1,288, LINCS-I 60,482, LINCS-II 49,104 and HepG2 957 model rows, each with three independently verified splits and control-only Ridge ablations. Two solver unit tests pass. HSP90 preparation produced six conditions but was deliberately excluded from training because reliable structures remain unresolved and two drugs cannot support the specified three-way drug holdout. This is a documented eligibility outcome, not a completed HSP90 model. Existing worklog content was preserved byte-for-byte and results appended as section 6.12, because section 6.11 already contains a concurrent literature update. See reports/perturbation-expansion-2026-11-22/completion_summary.json and verified_runs.json for completion evidence.
