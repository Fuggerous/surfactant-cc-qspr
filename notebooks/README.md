# notebooks

Executed notebooks with their printed output. They were run in a cloud environment with the versions in `requirements.txt`
(SI Table S6). Each notebook reads its inputs from the working folder: copy the files of `data/` and `data/curation/` next to
the notebook before re-running it.

| Notebook | What it does | Saved outputs |
|---|---|---|
| `63Case4_17a_data_validation` | Checks every compiled Cc value and structure against the literature, builds the curation stages D0 to D3 and the benchmark input files (Section 2.1, SI Table S1). | `data/` |
| `63Case4_24_publication_pipeline` | The analysis design end to end: descriptors and views, head-group families, series keys and clusters, splits, model fits, series anchor, regime B and external predictions, leakage audit, baselines and ablations, metrics with bootstrap intervals, applicability domain, prediction intervals, SHAP, structural increments, class models, imposed increments, the published benchmark, phase behavior, and the reproducibility record. Cell groups are labelled A1 to I4. | `results/publication_analysis/`, `results/structure_insight/`, `results/imposed_increments/`, `results/test_predictions_long.csv`, `results/leave_one_group_out_long.csv` |
| `63Case4_26a_v6_MV_nested_vs_regularCV` | Base model (members 1 to 4), comparison design, nested and non-nested random search. | `results/round26/v6_MV/` |
| `63Case4_26b_v7_MVH_nested_vs_regularCV` | Hybrid model (members 1 to 7), same protocol. | `results/round26/v7_MVH/` |
| `63Case4_26c_v9_MVH8_gate_nested_vs_regularCV` | Gated model (members 1 to 8 with the family gate), same protocol. | `results/round26/v9_MVH8_gate/` |
| `63Case4_26d_v17_MVH8_gate_anchor_current_nested_vs_regularCV` | Adopted model (gated, with the series anchor), same protocol. Defines the fitting engine used by `head_group_analysis/engine/engine26d.py`. | `results/round26/v17_MVH8_gate_anchor/` |
| `63Case4_26e_Q3_monotone_MVH8_gate_anchor_nested_vs_regularCV` | Monotone variant of the adopted model, same protocol. | `results/round26/Q3_monotone/` |
| `63Case4_26f_summary_all_versions` | Summary of the round-26 runs (11 models, intervals, corrected resampled t-tests with Holm adjustment). | `results/round26/summary_*` |
| `63Case4_26g_v17_library_defaults_no_tuning` | Adopted model with library-default learner settings. | `results/round26/v17_default/` |
| `63Case4_27a` to `63Case4_27e` | The five model versions under nested and non-nested Bayesian optimization (multivariate TPE, 100 trials). | `results/round27/<version>/` |
| `63Case4_27f_summary_bayesian` | Summary of the round-27 runs and the comparison with random search (SI Tables S10 and S11). | `results/round27/summary_*`, `results/round27/hyperparameters_*.xlsx` |
| `63Case4_20_phase_prediction` | An earlier phase-prediction run, kept as a record. It reads intermediate outputs of an earlier data-variant run that are not deposited; notebook 24 reproduces its phase results from deposited files (`results/publication_analysis/phase_*.csv`, `optimal_condition_errors.csv`). | none |

Notes

- Notebook 17a also read the original per-class source lists of the compilation (`Data_*.csv`, `Dataset.xlsx`); their content
  is carried in `data/Cc_dataset_179.xlsx` and `data/curation/validation_179.csv`.
- Rounds 26 and 27 use the comparison design (ten repeats of four-fold coverage-constrained CV built on D3; repeats 0 to 4 for
  development, 5 to 9 for confirmation). Notebook 24 uses the analysis design in `data/design_D0.json`.
- `results/round26/preregistration_r26_unseen.md` and `results/round27/preregistration_r27_bayesian.md` record the questions,
  predictions and analysis plan written before the confirmation repeats (round 26) and the Bayesian runs (round 27) were
  scored.
