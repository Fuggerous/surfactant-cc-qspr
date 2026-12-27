# head_group_analysis

Head-group analyses of manuscript Section 2.5.7 (results in Sections 3.5 and 3.7, Figure 6, SI Tables S19 to S23). No new
measurements are used.

| File | Content |
|---|---|
| `chem_analysis.py` | Additive head-group model (one term per head-group family, class-specific tail-carbon slopes, EO slopes for ionic and nonionic surfactants, one PO slope, and tail-shape terms), fitted in the analysis-design training sets (regime A) and with whole clusters held out (regime B); head-group terms at C12 with series-bootstrap intervals; compression of series means; agreement of the ensemble and additive-model offsets; increments by family. Writes `outputs/results.json` and the CSV tables (about 30 s). |
| `ad_intervals.py` | ROC analysis of leverage, dissimilarity and the absence of a measured series relative as flags for errors above 1 Cc unit, and cluster-wise 90% intervals after one measured series member. Writes `outputs/results_ad_int.json`. |
| `inputs/molecules.csv` | One row per D3 molecule: descriptors, reported Cc, family, series, regime B cluster (`group`) and predictions (`predB` regime B, `predA` regime A mean). Built by `build_table.py`. |
| `inputs/analysis_regimeA_predictions.csv`, `inputs/regimeA_with_sim.csv`, `inputs/regimeB_adopted_with_sim.csv` | Regime A and regime B predictions of the analysis design with nearest-training similarities (notebook 24). |
| `build_table.py`, `engine/engine26d.py` | Rebuild `inputs/molecules.csv`. `engine26d.py` runs the data and descriptor cells of notebook 26d without fitting any model; it needs RDKit and the other notebook dependencies and writes a temporary `engine/run/` folder. |
| `blind_test.py`, `blind_test_input.xlsx` | Frozen-model prediction of new literature surfactants before and after one series member is known. The template is empty: fill it with primary-source values first. Not used in the article. |
| `outputs/` | Deposited outputs of `chem_analysis.py` and `ad_intervals.py`. |

Run from the repository root:

```
python head_group_analysis/chem_analysis.py
python head_group_analysis/ad_intervals.py
```

Both scripts overwrite `outputs/`. Bootstrap seeds are fixed (7 and 11). In a clean Python 3.13 environment with the pinned
versions they reproduce the deposited outputs to within floating-point rounding (largest difference 3e-14).
