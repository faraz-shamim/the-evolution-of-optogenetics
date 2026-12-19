# Margin justification and readout gate (history-blind stage A), written 2026-12-15T14:17:57Z before any history label was joined to a score

Inputs: `results/endpoint/stageA_summary.json`, `stageA_animal_readout.tsv`, `stageA_session_diagnostics.tsv` (primary specification, 38 of 40 sessions scored; 2 sessions had fewer than 3 qualifying units; 4,847 held-out targets, 7 animals, 177 folds scored, 13 skipped).

Results (all history-blind):
- Intact coding separation (instruction R minus L, in training-SD units), animal-level: mean 0.139, minimum -0.080 (7 animals; per animal 0.094, -0.029, 0.220, 0.444, -0.053, -0.080, 0.376).
- Held-out instruction AUC of the scaled score, per animal: 0.51, 0.58, 0.56, 0.60, 0.51, 0.48, 0.61; mean 0.550; animals with AUC at least 0.55: 4 of 7.
- Noise floor (random class labels with prevalence 0.35, blocks of 20 targets, 500 draws): SD of the cohort mean 0.107 training SD; 95% of absolute cohort means below 0.216. The half-width of a 95% t-interval over 7 animals is therefore expected to be about 0.26 training SD.

Application of the frozen rules:
- Section 6.3: the retained margin requires an intact separation of at least 0.5 training SD. It is 0.139, so no equivalence claim is made at +-0.10 training SD (0.10 is about 72% of the intact separation, and the expected 95% interval half-width is about 2.6 times the margin). Bounds only are reported; displays at +-0.05 and +-0.20 are descriptive.
- Section 6.4: the relative margin (E6) is not computed (cohort mean intact separation below 0.5 and animals below 0.25).
- Section 10, gate G5: mean AUC 0.550 is below 0.60 and 4 animals (not 5) reach 0.55. The gate FAILS. Per the protocol the coding endpoint is reported as an unstable readout. The paper's conclusion is limited to what the data identify: bounds on the coding contrast expressed against the intact separation, plus the rate and behaviour checks (E4, E5). The 4 animals at or above AUC 0.55 are shown as a restricted subset (below the G4 minimum of 5 animals, so descriptive only).
- Gate G4 (at least 5 animals with at least 40 eligible pairs per class): met by pair counts (minimum 159 PL and 283 PN pairs per animal, before unit and session rules).

Blind diagnostics run after the stage-A freeze and before unmasking (exploratory, no history label used): the share of wide-spiking units with p < 0.05 for instruction in W1 was 12.4% (all outcomes) and 13.0% (correct trials), mean |d'| 0.14 to 0.20; with choice labels 16.7% and |d'| 0.18. Alternative readouts (correct-only training, correct-only targets, three other windows, all unit classes, no shrinkage) gave mean AUC 0.527 to 0.564. None improves the readout enough to pass G5, so the primary specification is unchanged and no amendment to the readout is made.

This justification was written by the lead (AI-assisted) and is a proposal for the authors to confirm or change; a different biological justification of the margin would need a readout that passes G5.
