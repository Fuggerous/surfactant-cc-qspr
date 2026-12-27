# figure_code

| Script | Figure | Run from the repository root |
|---|---|---|
| `fig2.py` | Figure 2, model architecture (schematic) | `python figure_code/fig2.py <out_dir>` |
| `fig3.py` | Figure 3, validation regimes and similarities | `python figure_code/fig3.py <out_dir> figure_code/inputs/Figure_3bc_data.npz` |
| `fig_chem.py` | Figure 6, head-group terms, series offsets and increments | `python figure_code/fig_chem.py <out_dir>` |
| `fig11.py` | Figure 11, use of the predicted Cc in formulation work (schematic) | `python figure_code/fig11.py <out_dir>` |
| `fig4.py` | SI Figure S3, model development and tuning | `python figure_code/fig4.py <out_dir>` |
| `fig6.py` | SI Figure S4, robustness and applicability-domain checks | `python figure_code/fig6.py <out_dir>` |

Figures 7 and 10 are drawn by `reference_benchmark/make_iecr_figures.py`. Figures 1, 4, 5, 8 and 9 and SI Figures S1 and S2
were drawn by notebook 24 (Figure 1 also uses notebook 17a).

Other files

- `style.py` (common figure style) and `schem.py` (drawing helpers for the schematics).
- `inputs/`: `Figure_3bc_data.npz` holds the head-group MDS coordinates, cluster labels and nearest-training similarities used
  in Figure 3b,c (computed in notebook 24, cell groups A7 and C2); the `v3_*.csv` files hold the summaries plotted in Figure S3.
- `relabel.py` and `relabel_all.py`: OCR-based replacement of text labels in raster panels drawn by the notebooks (same font
  and baseline; plotted data unchanged). `relabel_all.py` names the figures by the numbers of the draft in which the labels
  were changed, and its input folders must be set before use.

The scripts use Times New Roman or Liberation Serif. With either font installed, Figures 2, 3, 6, 11, S3 and S4 come out
identical, pixel for pixel, to the images in the submitted manuscript and SI.
