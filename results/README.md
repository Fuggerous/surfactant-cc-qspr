# results

Saved outputs of the notebooks and scripts. The label meanings (`v17_MVH8_gate_anchor`, `Test`, `Unseen repeats 5-9`,
`Q0`/`Q2`, and so on) are listed in the main README under "Names used in the files".

| Path | Written by | Content |
|---|---|---|
| `publication_analysis/` | notebook 24 | Analysis design: metrics with bootstrap intervals (`performance_with_ci.csv`, Table 5), parity regressions, error against similarity, applicability-domain points and summary, interval coverage by class, y-randomization, learning curve, seed check, SHAP values and importance, anchor coefficients and implied CH2 increment, errors by class and family, phase calls and probabilities, optimum-condition errors, laboratory predictions and scans, and the comparison with the published benchmark (`benchmark_vs_yunusov.csv`, `table9_predictions.csv`). |
| `structure_insight/` | notebook 24 | Measured increment pairs, model increments for single structural edits, agreement of model and measured increments, series offset and increment-residual decomposition, and the pooled versus class-specific comparison (`pooling_*.csv`, Section 3.3). |
| `imposed_increments/` | notebook 24 | Structure-only test with fixed increments (Sections 2.5.4 and 3.6, Figure S2): predictions under coverage, cluster holdout and family holdout, increments per training set, prespecified tests and decomposition. |
| `one_measurement/` | `one_measurement/one_measurement.py`, `one_measurement/lofo_stats.py` | One-measurement test for held-out clusters (Table 6, SI Table S16) and leave-one-family-out statistics (SI Table S9). |
| `round26/<version>/` | notebooks 26a to 26e, 26g | Comparison design with nested and non-nested random search: predictions for training, inner CV, development repeats 0 to 4, confirmation repeats 5 to 9, regime A, regime B and the external molecules; performance, paired comparisons, selected configurations and pipeline settings, search space and budget curve, reproducibility checks, and the curation table (`Table_S1_curation.csv`). |
| `round26/summary_*`, `round26/preregistration_r26_unseen.md` | notebook 26f | Summary of the round-26 versions, with intervals and corrected resampled t-tests. |
| `round26/v17_data_excel/` | the data cells of notebooks 26d and 26g (see the README sheet of each workbook) | Descriptor matrices of the adopted model: all 1281 descriptors before pruning (file 1), the three model-ready views fitted on the 165 D3 molecules (file 2), and file 2 without the RDKit view (file 3). |
| `round27/<version>/`, `round27/summary_*`, `round27/hyperparameters_*.xlsx`, `round27/preregistration_r27_bayesian.md` | notebooks 27a to 27f | Nested and non-nested Bayesian optimization, the comparison with random search and the selected hyperparameters (SI Tables S10, S11 and S18). |
| `test_predictions_long.csv` | notebook 24 | Regime A outer-test predictions of the analysis design for all ten repeats (1190 per model), one row per repeat, molecule and model (`Q0`, `Q2`). |
| `leave_one_group_out_long.csv` | notebook 24 | Regime B predictions of the analysis design, one row per molecule with its cluster (`group`). |
