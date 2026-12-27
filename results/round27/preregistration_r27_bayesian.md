# Round 27: Bayesian tuning (Optuna TPE) in place of random search (pre-registered 2026-11-01, before any score)

**Question.** Does a Bayesian search change any of the round-26 conclusions? The round-26 conclusions are:
- tuning gives no gain;
- regular CV is optimistic;
- v17 is the best version;
- library defaults are as good as tuning for v17.

**Search.**
- **Sampler:** Optuna TPESampler (multivariate, grouped), 100 trials per member in each training set. The first 10 trials are startup trials, and trial 0 is the round-24 settings.
- **Seed:** a fixed function of the member and the training set.
- **Search space:** the same as the round-26 random search.
  - Pipeline: descriptors 10/15/20/25/30/40, |r| 0.85/0.90/0.95, Yeo–Johnson on/off, hybrid clip 2/3/4.
  - XGBoost, extra trees and CatBoost: the same ranges as round 26.
- **Selection:** each member is tuned on its own; the objective is the pooled RMSE over the folds of the search.
- **Ensemble:** the gate, the averaging and the series-anchor weight λ (grid 0–1, chosen by CV) are as in round 26.

**Protocols.**
- **Nested:** the TPE objective is the 5-fold inner coverage CV inside each outer training set. The chosen settings are refitted on the outer training set and scored on the outer test fold.
- **Regular (non-nested):** the TPE objective is the pooled RMSE on the 4 outer test folds of each repeat, which are the folds that are reported.
- **On unseen data**, regular CV carries the settings TPE found on all 20 development test folds, frozen.
- **Fixed** (round-24 settings) is computed on the same fits as a check against round 26.

**Splits.** These are the round-26 splits:
- repeats 0–4 for Train, CV and Test;
- fresh repeats 5–9;
- the five external structures of Cc_unseen_6.xlsx, from the final model on all 165 molecules (stearate refitted without its identical molecule).

Regime B is not rerun.

**Predictions.**
- **P6.** On Test and Unseen 5–9, Bayesian nested CV equals random-search nested CV (round 26) for every version: the paired interval of the RMSE difference includes 0.
- **P7.** Bayesian regular CV is at least as optimistic as random regular CV (regular − nested on Test ≤ round-26 value). Once frozen, its development advantage disappears on Unseen 5–9: RMSE(unseen) − RMSE(test) > 0.
- **P8.** For v17, Bayesian nested CV equals library defaults (26g): the interval includes 0.
- **P9 (descriptive).** TPE finds settings with a lower inner-CV RMSE than trial 0 more often than random search did, but the outer-test gain per member stays near 0.

**Check.** The fixed arm reproduces the round-26 fixed predictions exactly; any difference means an engine error.

**The 11-model table for the paper:** 5 versions × Bayesian nested, 5 × Bayesian regular, and v17 with library defaults (26g).

**No model, setting or decision changes because of these scores.**
