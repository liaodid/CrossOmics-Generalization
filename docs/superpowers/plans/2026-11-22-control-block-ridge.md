# Control diagnostics and block Ridge implementation plan

Goal: execute the user's approved diagnostic sequence and append evidence to the original worklog. Native execution; preserve prior runs.

Spec: user's request and the preceding five diagnostic recommendations. Scope is C3A and LINCS I/II; no new task2 or protein training.

- [x] Test and implement exact two-block Ridge against independent normal equations, intercept and validation macro-drug selection. State alpha grid .1,1,10,100,1000,10000,100000; drug/dose block alpha 1,100,10000,1000000,100000000. Include state-only limit. No test tuning.
- [x] Original three drug splits: same saved features/scaling/targets; compare new model and train-only cell/pool means against originals.
- [x] Main seed: split pools into 60/20/20 stratified by cell and intersect with existing drug split, discarding discordant assignments. Re-select all features and preprocessing from new training only. Compare no-change, cell mean, pool fallback, state and ordinary/block Ridge on identical retained targets/rows.
- [x] Retrieve individual source controls; deterministic disjoint A/B halves, swap roles. Compare shared A vs independent B target subtraction with the same input A and target panel per orientation. No inference that source instances certify biological independence. Use state-only fitting to diagnose shared-control noise; source means verified.
- [x] Describe control differences and repeated-condition delta concordance without test-outcome filtering. Consider cell-specific drug interactions only after primary diagnostics; do not represent them as already completed.
- [x] Independently verify saved models, equations, masks, splits and metrics; append actual findings, uncertainty and scope to existing weekly MD, preserving previous bytes.

Review focus: shared pool leakage versus valid conditional evaluation; rank-limited state; scale-sensitive alpha; reassignment causes dataset changes; two-control C3A halves increase noise; later model selection is exploratory on already-inspected test sets.

Completion: 36 diagnostic protocols and 2 cellwise cohorts independently reconstructed, solver test and independent review passed. Original worklog appended at section 6.13 with byte-prefix preservation.
Ruling: also combine disjoint A/B controls with pool holdout, because shared-pool training can memorize either half. Compare fixed target halves in the report.
Ruling: completed the optional cell-specific diagnostic as 28 separately tuned state/ordinary models on the original main drug split; no test-selected winner.
Runtime correction: explicit UTF-8 decoding for JSON paths on Windows, then full independent verification rerun passed. Performance-only repeated-correlation vectorization was checked against persisted summaries in independent review.
