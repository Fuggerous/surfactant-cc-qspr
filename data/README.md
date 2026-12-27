# data

Cc dataset, curation record and split designs (manuscript Section 2.1, SI Table S1).

| File | Content |
|---|---|
| `Cc_dataset_179.xlsx` | Literature compilation of 179 surfactants. Sheet `dataset`: one row per surfactant (`row` id, name, SMILES without counterion, reported `Cc`, `class`, `head_group_family`, `head_group_series`, replicate values). Sheet `features`: the 234 model inputs computed from SMILES, for reference. Sheet `README` explains the columns. |
| `Cc_dataset_D0.xlsx` | D0, the compilation as used in the analysis design (179 surfactants). |
| `Cc_dataset_D1.xlsx` | D1: D0 with 18 source-backed structure corrections (`curation/corrections_D1.csv`). |
| `Cc_dataset_D2.xlsx` | D2: D1 without 11 records with conflicting measurements, incompatible conventions or structure–property mismatches (`curation/removals_D2.csv`); 168 surfactants. |
| `Cc_dataset_D3.xlsx` | D3, the modelling set: D2 with 11 computed nonionic labels replaced by measured medians and three removed; 165 surfactants (76 nonionic, 34 anionic, 14 cationic, 41 extended). `row` is the id in the 179-molecule compilation. |
| `curation/validation_179.csv` | Check of every compiled value against the literature: source, other reported values, their median, the difference, and references. |
| `curation/corrections_D1.csv` | The 18 structure corrections with old and new SMILES and the evidence. |
| `curation/removals_D2.csv` | The 11 removed records with the other reported values and the reason. |
| `curation/variants.json` | Row ids corrected (D1), removed (D2) and replaced (D3). |
| `curation/table_variants_common_clean.csv` | Model performance on the four curation stages for the molecules they share (Section 3.4, curation effect). |
| `design_D0.json` | Analysis design (regime A and regime B). `outer`: ten repeats of four-fold outer splits; `inner`: five inner folds for each repeat and outer fold (`"repeat|fold"`); `logo`: the regime B head-group cluster of each D0 row. The design is built on D0 and mapped to D3 (Section 2.4.5). |
| `Cc_unseen_6.xlsx` | External surfactants scored against the published benchmark (Section 3.9). Rows with a structure identical to a D3 molecule are treated as replicates, as described in the README sheet. |
| `Cc_benchmark_lab4.xlsx` | The four laboratory systems of Yunusov (2026) with oil, EACN, temperature, salinity, observed phase and the published predictions (Figure 9). |

Notes

- `SPXY_set` and `KS_per_class_set` are split labels from early model versions and are not used in the article.
- The `source` column of the dataset workbooks gives the file of the original compilation; the literature references are in
  `curation/validation_179.csv`.
- The D0 to D3 workbooks were built in notebook 17a from `curation/validation_179.csv`.
