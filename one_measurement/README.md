# one_measurement

| Script | Content | Outputs (deposited in `results/one_measurement/`) |
|---|---|---|
| `one_measurement.py` | One-measurement test for held-out clusters (Sections 2.5.5 and 3.8, Table 6, SI Table S16). In each multi-member series of a held-out cluster, every member in turn (k = 1), or every pair of members (k = 2), serves as the measured reference for the other members. The reference enters only through the series anchor, whose coefficients are fitted on the other six clusters; the ensemble is not refitted. Blend weights 0.25, 0.5, 0.75 and 1; cluster and series bootstraps (B = 4000, seed 7). | `one_measurement_predictions.csv`, `one_measurement_summary.csv`, `one_measurement_by_group.csv` |
| `lofo_stats.py` | Leave-one-family-out test for the 13 families with at least three molecules (Section 3.4, SI Table S9): uncertainty over molecules, families and hierarchically (B = 4000, seed 7) and an exact sign-flip test. | `lofo_uncertainty.csv`, `lofo_per_family.csv` |

Run from the repository root (each writes to the folder given):

```
python one_measurement/one_measurement.py . <out_dir>
python one_measurement/lofo_stats.py . <out_dir>
```

Inputs: `head_group_analysis/inputs/molecules.csv`, `results/round26/v17_MVH8_gate_anchor/predictions_regimeB.csv` and
`results/imposed_increments/family_out_predictions.csv`. The original runs read the same arrays from a saved state of notebook
26d. In a clean Python 3.13 environment with the pinned versions, `lofo_stats.py` reproduces the deposited files exactly and
`one_measurement.py` to within floating-point rounding (largest difference 3e-12). `reference_benchmark/` reads
`one_measurement_predictions.csv` as its input.
