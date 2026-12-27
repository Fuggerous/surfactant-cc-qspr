# supporting_information

The four Supporting Information workbooks listed in SI Table S17. Each workbook has a README sheet.

| Workbook | Content |
|---|---|
| `Supplementary_Data_S1_modeling.xlsx` | The three pruned descriptor views with labels for D3 and the external molecules, comparison-design fold labels (regime A) and regime B cluster assignments. |
| `Supplementary_Data_S2_descriptors.xlsx` | Surviving descriptors with definitions, ranges, selection shares and SHAP summaries; summaries by view and member; the full RDKit descriptor inventory. |
| `Supplementary_Data_S3_RDKit_descriptors.xlsx` | Definitions and ranges of the 217 RDKit descriptors, pruning flags and selection shares of the RDKit-view member. |
| `Supplementary_Data_S4_selection_record.xlsx` | Selection frequencies of the eight members across the 40 analysis-design training sets and the selected Morgan bit environments. |

The views in these workbooks were filtered on all 165 molecules and are meant for inspection. To reproduce cross-validation,
start from the unfiltered descriptors and refit the preprocessing inside each training fold (notebooks 24 and 26d).
