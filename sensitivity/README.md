# sensitivity

`series_key_sensitivity.py` compares the structural-series key of the article with a stricter key that separates linear,
branched and unsaturated tails (SI Table S14). The ensemble predictions are taken from the cached member predictions of the
comparison design; only the series anchor and its weight are recomputed.

The script cannot run from this repository alone. It needs the member-prediction cache that notebook 26d writes to
`results_round26/v17_MVH8_gate_anchor/cache/` when it is re-run; the cache is not deposited because of its size. Copy or link
that folder to `sensitivity/r26cache/cache`, then run `python sensitivity/series_key_sensitivity.py` from the repository root.
It also needs RDKit and joblib, and it loads the notebook-26d engine from `head_group_analysis/engine/`.
