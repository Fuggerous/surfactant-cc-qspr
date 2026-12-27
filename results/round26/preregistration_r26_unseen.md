# Round 26, part 2: train, CV, test and unseen data for the five versions (pre-registered 2026-10-31, before any unseen score)

**Question.** Do the scores each version reports on its development splits hold on data that no protocol saw?
The answer is given for nested CV, regular (non-nested) CV and the fixed settings.

**Sets** (R², RMSE and MAE for each, pooled over predictions):
- **Train:** each outer training set of development repeats 0–4 predicting its own rows.
- **CV:** 5-fold inner CV inside each outer training set.
- **Test:** outer test folds of repeats 0–4, 590 predictions. These are the round-26 numbers.
- **Unseen repeats 5–9:** five new coverage-constrained repeats.
  - Outer seeds are 5005–5009 and inner seeds are 6050–6094. These seeds have never been used.
  - The design rules are the same as for repeats 0–4.
- **External:** the rows of Cc_unseen_6.xlsx that have a structure.
  - These are iC12PhE18, sodium tridecyl sulfonate, sodium stearate, dodecyl sulfobetaine and cocamidopropyl betaine. The gemini row has no SMILES and is skipped.
  - They are predicted by a final model trained on all 165 molecules.
  - Sodium stearate has the same structure as a training molecule. It is predicted by a refit without that molecule, as in round 19.
  - Its reference value (−1.20) is the Table 9 value, which matches the Abbott value for C16; the C18 value is −0.75. It is reported as given and flagged.

**What each protocol carries to unseen data** (what it would ship):
- **Nested:** the procedure. Inner CV picks the configuration and λ inside every new training set. For the final model, a 5-fold coverage CV on the training rows (seed 7000) does this.
- **Regular:** the per-member configuration and λ that scored best on the development test folds (repeats 0–4, pooled), frozen.
- **Fixed:** configuration 0. λ comes from the inner CV, as in development.
- **Reported alongside:** regular CV re-run on repeats 5–9, choosing on their own test folds. This shows whether its optimism repeats.

**Predictions:**
- **P1.** Nested and fixed reproduce. For RMSE(unseen 5–9) − RMSE(test 0–4), the paired bootstrap interval over molecules includes 0.
- **P2.** Regular CV's development advantage does not carry over:
  - RMSE(unseen, regular frozen) − RMSE(test, regular) > 0;
  - RMSE(unseen, regular frozen) − RMSE(unseen, nested) has an interval that includes 0;
  - regular CV re-selected on 5–9 is again optimistic against nested on the same splits.
- **P3.** On repeats 5–9 under nested CV, the order of versions is the development order: v17 ≈ Q3 < v9 ≈ v7 < v6.
- **P4.** The external set (n = 5) is descriptive only, with no test. R² on five molecules is reported but not interpreted. MAE is set against round 19 (v17 on D3: 1.07).
- **Train − CV gap:** reported as the overfitting indicator. **CV − test agreement:** reported as the check on internal validation.

**No model, setting or decision changes because of these scores.**

## Addendum, 1 Nov 2026, before the library-default run: v17 without tuning (63Case4_26g)

**Arm.** v17 (MVH8 + family gate + series anchor) is rebuilt with the learners at their **library defaults**:
- XGBRegressor(): 100 trees, learning rate 0.3, depth 6, min_child_weight 1, no subsampling;
- ExtraTreesRegressor(): 100 trees, all features per split;
- CatBoostRegressor(): 1000 iterations, depth 6, l2 3, learning rate set by CatBoost from the data size (about 0.03 for 135 rows).

Only the seed, one thread and silent logging are passed.

**What stays the same:**
- The pipeline keeps the framework settings: 25 descriptors per member, |r| > 0.90 pruning, Yeo–Johnson and hybrid clip 3.
- The anchor weight λ is still chosen by inner CV, as in every arm.
- The splits are those of the other notebooks: repeats 0–4, repeats 5–9, the external molecules and regime B.
- The reported row is the "fixed" protocol, which is configuration 0, the defaults.

**P5.** Library defaults are worse than both tuned forms of v17 on Test and on Unseen 5–9:
- worse than v17 nested CV;
- worse than v17 with the round-24 settings;
- in both cases RMSE(default) − RMSE(tuned) > 0, with the paired interval above 0.

Whether untuned v17 still beats the tuned older versions (v6, v7, v9 under nested CV) is left open. It is reported with a paired bootstrap and a corrected t-test with Holm.

**The table for the paper has 11 models:** the five versions under nested CV, the five under regular (non-nested) CV, and v17 with library defaults.
