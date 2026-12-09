# ProCan task 2 experiment plan

Goal: download versioned basal RNA, MS protein and model annotations; verify paired cell lines and PTDS overlap; run a reproducible Ridge baseline.
Spec: user's 2026-11-20 request in this chat; basal RNA -> basal MS proteome, no perturbation input.
Execution: native, continuous. Research artifacts are added in dedicated new directories; preserve all existing uncommitted work. No merge/push or automatic commits.

- [ ] Download official versioned files into data/procan-task2/raw. Record URLs, lengths and SHA256; verify ZIP CRC and inspect schemas. If the official host is unavailable, diagnose access or use a documented author mirror without substituting synthetic data.
- [ ] Implement script/procan_task2.py; test pairing rejects duplicates and masked metrics never score missing labels. Export sample/feature QC, exclusions, stable-ID pairs and PTDS name/alias mapping.
- [ ] Establish fixed group holdout (seed 20261120), grouping related model/patient identifiers when available. Reserve PTDS overlapping models from development. Split before feature coverage/variance filtering and all learned preprocessing. Candidate sample QC: >=2000 measured proteins, finite RNA, >=5000 expressed genes; document any evidence-based adjustment before training.
- [ ] Fit Ridge to observed training labels, compare training mean; inner validation chooses alpha. Start with sufficiently complete protein targets (>=90% development coverage), fit per-target observed rows or a documented complete-target panel, never score imputed labels. RNA uses train-selected variable genes; centering/scaling fit only on training rows. Export predictions, per-protein metrics, configuration and selected alpha.
- [ ] Verify pairing counts against matrix shapes; verify disjoint groups, finite predictions, metric recomputation and PTDS coverage. Produce Chinese TXT report and machine-readable summary.

Review focus: repeated model IDs; RNA already log transformed; protein missingness; relatives crossing split; shared cell-line identity being misrepresented as same-biospecimen pairing.

Progress: official public download pages verified; direct file connections currently time out during TLS; investigating network route. Prior author metadata counted 935 pairs; do not treat this as final matrix-QC result.

## Execution ledger (completed 2026-11-20)

- [x] User downloaded all four official files; ZIP CRC, lengths and SHA256 recorded. Incomplete author mirror was deleted at explicit user request.
- [x] Matrix pairing and QC completed: 948 protein models, 1898 RNA models, 923 pairs, 922 numeric-QC pass, 920 conservative eligible models. 19 PTDS labels map to 17 unique eligible models.
- [x] Ruling: count >=10000 finite RNA features rather than >=95% of the union annotation. Broad has structural absence for 4706 union genes, identical across its samples; a union missingness threshold would incorrectly exclude all Broad models. No model training had occurred before this correction.
- [x] Ruling: first CPU pilot uses the 100% training-observed protein panel (1002 targets), a fixed internal validation set, and no refit. This delivers ordinary Ridge without imputed labels or thousands of separate masked regressions. It is explicitly not the planned later 90%-coverage/full-panel or five-fold benchmark.
- [x] Split 577 train / 145 validation / 181 test / 17 PTDS identity holdout. Ordinary dual Ridge, 5000 train-selected RNA features, alpha10000 selected on validation. CPU stage7.44 seconds.
- [x] Five regression tests pass; independent saved-model prediction and metric recomputation passes; read-only scientific/code review reports no blocker. Review limits: 1002-protein panel and ProCan-labelled PTDS identity holdout only.
- [x] Chinese report, QC and overlap tables, exclusions, source-version changes, saved model, predictions and metrics delivered in reports/procan-task2-2026-11-20.
