# reference_benchmark

Same-reference benchmark and scan study (manuscript Sections 2.5.8, 3.8 and 3.9; Figures 7 and 10; SI Tables S24 to S29).
Computed only from saved outputs in this repository, with no refitting and no new data.

| File | Content |
|---|---|
| `iecr_reference_benchmark.py` | Methods M0 to M5 given the same measured reference: rotating references (118 targets in 32 series) and the locked rules (middle-ranked, shortest and longest tail-carbon rank, 86 targets each), two references, reference noise, and the first scan study. Writes the files of `outputs/`. |
| `iecr_scan_extension.py` | Adds M4 to the scan study, the fixed first scans of 5, 7, 9 and 11 points with paired series-bootstrap differences against M0, and the fully nested calibration check for the class prior, M1 and M2. Writes the files of `outputs_extension/`. |
| `make_iecr_figures.py` | Draws Figures 7 and 10 (PNG, JPEG and TIFF at 650 dpi). |
| `outputs/`, `outputs_extension/` | Deposited outputs; `out_console.txt` is the printed summary of each run. In the output files, `S0` is the class prior, `S1` is M0, and `middle-homolog` is the middle-ranked reference rule. |

Run from the repository root:

```
python reference_benchmark/iecr_reference_benchmark.py . <out_dir>
python reference_benchmark/iecr_scan_extension.py . <out_dir>
python reference_benchmark/make_iecr_figures.py figure_code reference_benchmark/outputs <figure_dir> reference_benchmark/outputs_extension
```

Each analysis script runs in about one minute. In a clean Python 3.13 environment with the pinned versions, both reproduce the
deposited outputs byte for byte, and the figure script reproduces Figures 7 and 10 of the submitted manuscript pixel for pixel.
