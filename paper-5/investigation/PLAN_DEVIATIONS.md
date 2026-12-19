# Deviations from the frozen exploratory plan (sha256 2c08647041a3e396752955756d3194b38e55116d0514b3b0953727ec2067caf8)

## D1. Instruction-versus-choice evaluation also applied to the ALM positive-control cohort (2026-12-16T18:49:38Z)

What was planned: the positive control (plan section 6) used the instruction label for all outcomes, with the windows, decoders and population-size subsampling of sections 2 to 4. The choice analysis (section 5) was planned for the thalamic cohort only.
What happened: the prespecified positive control was run first and was not recovered by its own rule (ALM, decoder D0, window W1: cohort mean AUC 0.574, 5 of 7 animals at or above 0.55; threshold 0.60). The ALM AUC was modest in all windows and decoders (0.54 to 0.61).
Deviation: because ALM delay activity is known to predict the lick direction, and an instruction label that includes error, early-lick and no-response trials may blur this, the instruction-versus-choice evaluation of plan section 5 (identical code, correct and incorrect responses only, matched training sets) was added for the ALM cohort. It is a post hoc extension of the positive control, decided after the prespecified result was known; both results are reported, the prespecified one first. Nothing else was added.
Decision rule unchanged: the section 9 gate does not use this analysis.

## D2. Sign convention of the injected loss (recorded 2026-12-16T20:00:34Z)

What was planned: plan section 7 gives the injected shift as +Delta/2 for right and -Delta/2 for left instructions on previous-light targets, which increases the right-minus-left separation.
What was executed: `src/inv_inject.py` applies the reverse signs, -Delta/2 for right and +Delta/2 for left instructions, which reduces the separation, so that the analysis estimates the detectability of a loss of separation (the question the plan asks). The saved exactness check (`results/injection/exactness_check.json`) confirms the shift to floating-point precision. The frozen text states the signs of an increase; the executed analysis is the loss, and every report uses the loss. The frozen plan file and its hash are unchanged.
Presentation: in the main-text figure the dashed reference line is the injected effect (-Delta); the mean estimate at Delta = 0 is not zero (permuting labels within blocks keeps between-block structure and any effect already present in the scores) and is reported with the detectability results.

## D3. Nesting of the unit screen inside the inner validation of D1 (recorded 2026-12-16T20:00:34Z)

What was planned: plan section 2 requires feature selection, normalisation, unit screening and hyperparameters to be fitted within training partitions, with nested validation for D1.
What was found: the first implementation of D1 computed the unit screen (rate floor, non-constant units) and any population-size draw on the whole outer training set and then standardised within each inner split. The inner validation blocks therefore contributed to the screen that determined the columns used for choosing the penalty. No outer test trial was involved, so the held-out scores were not affected by it, but the nesting was incomplete.
Correction: the unit screen, the population-size draw (seeded by session, window, size, draw, fold and inner split) and the standardisation are now recomputed from the inner training rows in every inner split (`inv_core.inner_features`); the final model is fitted on the outer training set with the selected penalty as before. D0 and D2 have no inner selection and are unchanged. Every decoding run (thalamus and left ALM; main, choice and population-size modes) was repeated with the corrected D1, all summaries, readings, figures and numbers were regenerated, and the pre-correction predictions and summaries are retained under `investigation/results/precorrection` with digests. The decision thresholds, windows, sizes and seeds were not changed.
