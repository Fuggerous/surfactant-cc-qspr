# Surfactant characteristic curvature: data and code

Data and code for the article

> **Measurement-Efficient Prediction of Surfactant Characteristic Curvature: Head-Group Transferability, Series-Level Bias, and Single-Reference Calibration**
> Affan Dulyadech, Uthaiporn Suriyapraphadilok, Ampira Charoensaeng, Natthapong Sueviriyapan
> The Petroleum and Petrochemical College, Chulalongkorn University, Bangkok, Thailand
> Submitted to *Industrial & Engineering Chemistry Research* (December 2026)

The repository holds the curated Cc dataset (165 surfactants), the curation record, every split definition, the held-out
predictions of all model versions, the executed notebooks that fitted the models, and the scripts behind the head-group
analysis, the one-measurement test, the same-reference benchmark, the scan study and the figures. Release `v1.0.0`
corresponds to the submitted manuscript. An archived copy with a DOI will be added when the article is accepted.

## Contents

| Folder | Contents |
|---|---|
| [`data/`](data/) | Literature compilation (179 surfactants), curation stages D0 to D3 (D3 is the 165-molecule modelling set), curation record, analysis-design splits, external surfactants and the four laboratory systems. |
| [`notebooks/`](notebooks/) | Executed notebooks: data validation (17a), the publication pipeline for the analysis design (24), the five model versions under nested and non-nested random search (26a to 26e), library defaults (26g), nested Bayesian optimization (27a to 27e), the version summaries (26f, 27f), and an earlier phase-prediction run (20). |
| [`results/`](results/) | Saved outputs of the notebooks: per-prediction tables, performance summaries with intervals, increments, offsets, the fixed-increment test, the one-measurement test and the class-model comparison. |
| [`head_group_analysis/`](head_group_analysis/) | Additive head-group model, series levels and offsets, increments by family (Section 2.5.7, SI Tables S19 to S21), ROC analysis of error flags and intervals after one measured member (SI Tables S22 and S23). |
| [`one_measurement/`](one_measurement/) | One-measurement test for held-out clusters (Sections 2.5.5 and 3.8, Table 6, SI Table S16) and leave-one-family-out statistics (SI Table S9). |
| [`reference_benchmark/`](reference_benchmark/) | Same-reference benchmark of methods M0 to M5, reference rules, reference noise and the scan study (Sections 2.5.8, 3.8 and 3.9; Figures 7 and 10; SI Tables S24 to S29). |
| [`sensitivity/`](sensitivity/) | Stricter series-key sensitivity (SI Table S14). Needs a model cache that is not deposited; see the folder README. |
| [`figure_code/`](figure_code/) | Plotting code for Figures 2, 3, 6 and 11 and SI Figures S3 and S4, shared style and drawing helpers, and the label-replacement scripts used on raster panels. |
| [`figures/`](figures/) | The submitted figures (Figures 1 to 11 and SI Figures S1 to S4) as JPEG files at 650 dpi. |
| [`supporting_information/`](supporting_information/) | The four Supporting Information workbooks listed in SI Table S17. |

## Setting up

Python 3.13 with the versions in `requirements.txt` (the versions of the analysis environment, SI Table S6):

```
python -m venv .venv
.venv/bin/pip install -r requirements.txt        # Windows: .venv\Scripts\pip install -r requirements.txt
```

The scripts below need only numpy, pandas, scipy, scikit-learn, matplotlib and openpyxl. RDKit, XGBoost, CatBoost, SHAP,
UMAP, mrmr_selection and Optuna are needed to re-run the notebooks. The figure scripts use Times New Roman or its metric
twin Liberation Serif; with another serif font the figures are drawn correctly but are not pixel-identical.

## Reproducing the results

Run every command from the repository root. The scripts read only files in this repository.

| Step | Command | Writes | Run time |
|---|---|---|---|
| Head-group analyses | `python head_group_analysis/chem_analysis.py` | `head_group_analysis/outputs/` (results.json and CSV tables) | about 30 s |
| Error flags and intervals | `python head_group_analysis/ad_intervals.py` | `head_group_analysis/outputs/results_ad_int.json` | seconds |
| One-measurement test | `python one_measurement/one_measurement.py . <out>` | the three `one_measurement_*.csv` files | about 50 s |
| Family-out statistics | `python one_measurement/lofo_stats.py . <out>` | `lofo_uncertainty.csv`, `lofo_per_family.csv` | seconds |
| Same-reference benchmark | `python reference_benchmark/iecr_reference_benchmark.py . <out>` | the files of `reference_benchmark/outputs/` | about 1 min |
| Scan study | `python reference_benchmark/iecr_scan_extension.py . <out>` | the files of `reference_benchmark/outputs_extension/` | about 1 min |
| Figures 7 and 10 | `python reference_benchmark/make_iecr_figures.py figure_code reference_benchmark/outputs <out> reference_benchmark/outputs_extension` | Figure 7 and Figure 10 (PNG, JPEG, TIFF) | seconds |
| Figure 3 | `python figure_code/fig3.py <out> figure_code/inputs/Figure_3bc_data.npz` | Figure 3 (PNG, JPEG, TIFF) | seconds |
| Figures 2, 6, 11, S3, S4 | `python figure_code/fig2.py <out>` (likewise `fig_chem.py` for Figure 6, `fig11.py`, `fig4.py` for Figure S3, `fig6.py` for Figure S4) | one figure each | seconds |

`chem_analysis.py` and `ad_intervals.py` overwrite the files in `head_group_analysis/outputs/`; the other scripts write to the
folder you give. Bootstrap seeds are fixed in the scripts.

These steps were checked on 27 December 2026 in a clean Python 3.13 environment with the pinned versions. The benchmark and
scan outputs, `results_ad_int.json`, the increment tables and the family-out statistics were identical to the deposited
files. The head-group model outputs agreed to within 3e-14 and the one-measurement outputs to within 3e-12 (floating-point
rounding). Figures 2, 3, 6, 7, 10, 11, S3 and S4 were identical, pixel for pixel, to the images in the submitted manuscript
and SI (Figure 3 with the corrected panel c legend); Figures 2, 6, S3 and S4 are
saved as PNG by the scripts, so their JPEG copies in `figures/` differ from the script output only by JPEG compression.

**Model fits.** The notebooks contain the full pipeline and its printed output. Every fitted step (imputation, descriptor
filtering, mRMR selection, Yeo–Johnson transformation, scaling, tuning, anchor fitting and anchor weight) is fitted inside each
training fold (Section 2.3.3 and SI Algorithm S1). Descriptor filtering and ranking are in notebook 26d, cells 12, 13 and 15
(`FoldContainedDescriptorPrep`, `MRMRRankTransformer`, `TrainingSetFitter.rank_topk`). Seeds, software versions and file
hashes are listed in SI Table S6. The notebooks read their inputs (`Cc_dataset_D3.xlsx`, `design_D0.json`, the curation
files and, for notebook 24, `Cc_unseen_6.xlsx` and `Cc_benchmark_lab4.xlsx`) from the working folder, so copy the files of
`data/` and `data/curation/` next to the notebook before running it, as `head_group_analysis/engine/engine26d.py` does.
Notebook 24 writes to `results_publication/`, notebooks 26a to 26g to `results_round26/<version>/` and notebooks 27a to 27f to
`results_round27/<version>/`; the deposited copies of these outputs are in `results/`. The SI workbooks hold descriptor views
filtered on all molecules; for cross-validation, start from the unfiltered descriptors computed in the notebooks.

## Where each table and figure comes from

Section, table and figure numbers refer to the submitted manuscript and its Supporting Information (SI). "Notebook 24, B1"
means cell group B1 of `notebooks/63Case4_24_publication_pipeline_cloud_executed.ipynb`.

**Main tables**

| Item | Content | Files |
|---|---|---|
| Table 1 | Dataset composition and Cc distribution | `data/Cc_dataset_D3.xlsx`; notebook 24, B1 |
| Table 2 | The eight ensemble members | definitions in notebook 26d |
| Table 3 | Split designs | `data/design_D0.json` (analysis design); comparison-design seeds and folds in notebook 26d and SI workbook `Supplementary_Data_S1_modeling.xlsx` |
| Table 4 | Development steps, comparison design | `results/round27/` (nested Bayesian search), `results/round26/` (nested random search, library defaults); notebooks 26a to 26g, 27a to 27f |
| Table 5 | Validation statistics, analysis design | `results/publication_analysis/performance_with_ci.csv`; notebook 24, E2 |
| Table 6 | Error per held-out cluster before and after one reference | MAE: `reference_benchmark/outputs/A_per_cluster_analysis_design.csv` (M0 and M5); RMSE: `results/one_measurement/one_measurement_by_group.csv` |
| Table 7 | Comparison with earlier Cc models | literature values; this work from Table 5 and the benchmark outputs |

**Main figures**

| Item | Source |
|---|---|
| Figure 1 | notebook 24, B1, and notebook 17a (curation stages) |
| Figure 2 | `figure_code/fig2.py` (schematic) |
| Figure 3 | `figure_code/fig3.py`; panels b and c from `figure_code/inputs/Figure_3bc_data.npz` (notebook 24, A7 and C2) |
| Figure 4 | notebook 24, E3 and E6; `results/publication_analysis/` |
| Figure 5 | notebook 24, F1 to F6; `results/publication_analysis/shap_*.csv`, `results/structure_insight/` |
| Figure 6 | `figure_code/fig_chem.py` from `head_group_analysis/outputs/` |
| Figure 7 | `reference_benchmark/make_iecr_figures.py` from `reference_benchmark/outputs/` |
| Figure 8 | notebook 24, H1 and H2; `results/publication_analysis/phase_*.csv` |
| Figure 9 | notebook 24, G1 and H2; `results/publication_analysis/laboratory_*.csv`, `data/Cc_benchmark_lab4.xlsx` |
| Figure 10 | `reference_benchmark/make_iecr_figures.py` from `reference_benchmark/outputs_extension/` |
| Figure 11 | `figure_code/fig11.py` (schematic) |

Figures 1, 4, 5, 8 and 9 and SI Figures S1 and S2 were drawn by the notebooks; some of their text labels were later replaced in
the raster images with `figure_code/relabel.py` and `relabel_all.py`, without changing the plotted data.

**SI tables and figures**

| Item | Source |
|---|---|
| Table S1 | `data/curation/`, notebook 17a; copies in `results/round26/*/Table_S1_curation.csv` |
| Table S2 | notebook 24, A4 and A4b; SI workbook `Supplementary_Data_S2_descriptors.xlsx` |
| Table S3 | notebook 24, A7; cluster labels in `data/design_D0.json` (`logo`) and `results/leave_one_group_out_long.csv` |
| Table S4 | notebook 24, C3 and D5 |
| Table S5 | `results/structure_insight/increment_pairs.csv` |
| Table S6 | notebook 24, I4; `results/publication_analysis/seed_check.csv`; `requirements.txt` |
| Table S7 | notebook 24, D9 and F4; `results/structure_insight/pooling_*.csv` |
| Table S8 | notebook 24, D10 |
| Table S9 | `results/leave_one_group_out_long.csv`, `results/one_measurement/lofo_*.csv`, `results/imposed_increments/tests.csv` |
| Tables S10 and S11 | `results/round26/summary_11_models.xlsx`, `results/round27/summary_round27_bayesian.xlsx` |
| Table S12 | `results/round26/summary_train_cv_test_unseen.csv`, `results/round27/`, `results/publication_analysis/benchmark_vs_yunusov.csv` |
| Table S13 | notebook 24, D11; SI workbook `Supplementary_Data_S4_selection_record.xlsx` |
| Table S14 | notebook 24 (Part D, sensitivity fits); stricter series key: `sensitivity/series_key_sensitivity.py` |
| Table S15 | `results/publication_analysis/interval_coverage_by_class.csv`; notebook 24, E6 |
| Table S16 | `results/one_measurement/one_measurement_summary.csv` |
| Table S17 | `supporting_information/` |
| Table S18 | `results/round26/*/search_space.csv`, `results/round27/hyperparameters_*.xlsx` |
| Tables S19 to S21 | `head_group_analysis/outputs/` (`head_group_terms.csv`, `series_levels.csv`, `series_offsets.csv`, `increments_by_family.csv`, `results.json`) |
| Tables S22 and S23 | `head_group_analysis/outputs/results_ad_int.json` |
| Tables S24 to S26 | `reference_benchmark/outputs/` (`A_*.csv`, `results_iecr_benchmark.json`) |
| Tables S27 to S29 | `reference_benchmark/outputs_extension/` (`C_*.csv`) and `reference_benchmark/outputs/B_*.csv` |
| Figure S1 | notebook 24, E4 |
| Figure S2 | notebook 24, F7 to F9; `results/imposed_increments/` |
| Figure S3 | `figure_code/fig4.py` |
| Figure S4 | `figure_code/fig6.py` from `results/publication_analysis/` |

## Names used in the files

The files keep the labels of the analysis runs. Their meaning in the manuscript:

| Label in files | Meaning in the manuscript |
|---|---|
| `v6_MV` | base model, members 1 to 4 |
| `v7_MVH` | hybrid model, members 1 to 7 |
| `v9_MVH8_gate` | gated model, members 1 to 8 with the family gate |
| `v17_MVH8_gate_anchor` | adopted model (gated, with the series anchor) |
| `Q3_monotone` | monotone variant of the adopted model |
| `v17_default` | adopted model with library-default learner settings |
| round 26 / round 27 | nested random search (30 configurations) / nested Bayesian optimization (TPE, 100 trials); each also run without nesting (`regular`) |
| `Test`, `repeats 0-4` | development repeats |
| `Unseen repeats 5-9`, `fresh` | confirmation repeats |
| `External` | the five scored benchmark surfactants |
| `coverage`, regime A | splits that keep a measured series member in training |
| `logo`, `leave_one_group_out`, `group`, `B_group`, regime B | head-group cluster holdout; clusters 0 to 6 are G0 to G6 |
| `lofo`, `family_out` | leave-one-family-out analysis |
| `S0`, `S1` (benchmark outputs) | class prior, and M0 (gated ensemble without a reference) |
| `middle-homolog` (benchmark outputs) | the middle-ranked reference rule |
| `Q0`, `Q2` (notebook 24 outputs) | gated eight-member ensemble without the series anchor, and the adopted model (`Q0` plus the anchor); under cluster or family holdout the anchor is inactive, so `Q0` and `Q2` coincide |
| `Q5`, `Q6` | structure-only models with imposed (fixed) increments (Sections 2.5.4 and 3.6) |
| `zero_shot` | prediction before any series member is measured |

## Notes on the data

- Cc values were compiled from published HLD studies; the sources are listed in `data/curation/validation_179.csv` and in the
  manuscript references.
- Technical-grade ethoxylates and propoxylates are represented by their average EO and PO numbers.
- All 12 PO pairs in D3 give exactly +0.15 Cc units per PO unit, which suggests that the reported values share a fixed PO
  contribution (Section 3.7).
- Some cationic Cc values were calculated with an oil-sensitivity coefficient of 0.71 in the original source (Section 1 and
  the curation record).
- The columns `SPXY_set` and `KS_per_class_set` in the dataset workbooks are split labels from early model versions and are
  not used in the article.

## Licence

Data, results, figures and workbooks are released under CC BY 4.0; code (notebooks and `.py` files) under the MIT licence.
See [`LICENSE`](LICENSE) for the exact split. When you use the Cc values, please also cite the original measurements.

## Citation

Please cite the article and this repository. Citation metadata are in [`CITATION.cff`](CITATION.cff); GitHub shows them under
"Cite this repository".

## Contact

Natthapong Sueviriyapan (corresponding author), The Petroleum and Petrochemical College, Chulalongkorn University,
natthapong.su@chula.ac.th
