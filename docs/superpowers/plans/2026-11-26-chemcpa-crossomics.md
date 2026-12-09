# chemCPA cross-omics pilot implementation plan

Goal: execute the user's approved chemCPA-derived basal-imputation experiment in both directions, preserving previous experiments.
Spec: user-approved discussion in this chat; measured control -> predicted other basal modality -> treated target modality. No treated auxiliary modality enters inputs.
Architecture: frozen ProCan translators plus chemCPA MLP / GeneralizedSigmoid modules in a small residual response network. This is a derived baseline, not reproduction of full chemCPA adversarial training.
Execution: native. New files only in the existing checkout because required prepared datasets and prior scripts are untracked there; no unrelated changes or automatic commits.

- [ ] Pin official upstream commit and license; probe local hardware and isolated dependencies.
- [ ] Test dose-zero behavior, masked labels, equal-drug aggregation, grouped splits and train-only preprocessing before implementing.
- [ ] Train both directional translators on the existing ProCan train/validation split, excluding PTDS holdouts; independently evaluate ProCan test. Use common-panel within-sample ranks for platform robustness; explicitly label this an exploratory cross-platform assumption.
- [ ] Run protein/PTDS and RNA/sciPlex3 arms on previous unseen-drug split; compare single, capacity-matched second branch, true cross-omics translator, shuffled-pair translator. Freeze translators. Three fixed initialization seeds, identical response training budget.
- [ ] Run joint drug/control-pool holdout sensitivity for RNA with the same prespecified recipe; do not claim PTDS instrument pools are biological batches.
- [ ] Save models, features, preprocessing, validation histories, predictions, per-drug metrics, paired drug bootstrap intervals and machine-readable protocol. Verify outputs and independently review scientific leakage risks.

Evaluation: primary raw-scale delta MSE, conditions averaged within drug then drugs equally weighted; paired drug bootstrap comparing cross-omics vs capacity control. Secondary delta MAE, delta Pearson, sign accuracy (nonzero observed changes; not significance), per-target error and predefined Nature panel subset where measured. Absolute correlation not primary. Test labels never select hyperparameters or targets. Reused test split is exploratory, not a new confirmatory holdout. Bootstrap is conditional on these datasets, not independent biological replication.

Rulings: single fixed 24h endpoint; PTDS numeric dose constant, unit unknown, no dose generalization claim. Rank translator outputs represent standardized predicted basal features, not calibrated absolute concentrations. No claim that estimated auxiliary modality adds independent measured information. No GPU connection assumed.

Execution update: user requested a portable package for manual operation on the laboratory 5090 through desktop-control software. Therefore full 200-epoch/three-seed jobs are provided as launch scripts, not represented as completed locally. Official upstream pinned to 43e830eb0958c54e4aa64442c17ec0fed19b3f15. CPU smoke completed for both arms and RNA joint pool holdout, five models each, three epochs. Six behavior tests pass; independent recomputation of all 15 saved model metrics and group-isolation checks passes. Two review findings fixed: protocol-specific target selection and rejection of nonfinite predictions. Added 17 masked-label Nature targets to the 331 primary protein panel; primary validation/testing stays on 331. Nature results are descriptive per-target MSE, not separately inferential.

Deliverable: output/chemcpa-crossomics-5090-20261126.zip with full upstream source/license, prepared data, isolated environment instructions, GPU validation, smoke/full runners and SHA256 manifest. Target-machine CUDA validation and formal training remain user-operated. CPU environment torch2.15.0+cpu differs from specified portable torch2.7.1/cu128; no claim of GPU test completion.
