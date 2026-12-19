# Protocol v1: previous-trial cortical photoinhibition and next-trial thalamic instruction coding

Internal protocol. It is not a public preregistration. Frozen (hash and UTC) in `DECISION_LOG.md` before any spike-based history contrast is computed.

## 0. Status and disclosure of prior inspection

This protocol replaces the earlier Paper 5 scope (a robustness analysis of same-trial photoinhibition effects, and a later systematic evidence map). Those records stay untouched in `papers/paper05_precision_causality/`.

Inspection that preceded this freeze, so that nothing is presented as blind when it was not:

1. The earlier Paper 5 work computed same-trial light-minus-no-light firing contrasts in 840 specifications on these same files. It also tabulated whether light trials ever followed light trials (never, 0 of 6,596 stimulated trials with a successor) and removed controls that followed a delay-light label in one sensitivity analysis (S4 stratum, estimate −2.39 to −2.33 spikes/s). No spike-based previous-light contrast, no coding direction and no next-trial rate or behaviour comparison had been computed.
2. In this workstream, before the freeze, the lead (a) read the NWB schema of one file, (b) inventoried all 137 extracellular files (subjects, regions, stimulation sites, trial columns, counts, chronology), (c) tabulated trial status by outcome and by position in the 40 sessions of the selected cohort, (d) tabulated go-cue timing against pole withdrawal, (e) read unit coordinates and spike widths. None of these steps used a spike time inside a trial window or the previous-light label together with a neural or behavioural outcome of the next trial.
3. Window choices below were fixed after reading the delay timing in (d) and a published coding-direction definition (Inagaki et al., Cell 2022, last 600 ms of the delay). They were not tuned on any history contrast.

## 1. Question and estimands

Question. In the documented left-ALM photoinhibition protocol, how does thalamic instruction-associated activity on the next no-light trial differ after a light trial versus after a no-light trial, and what magnitude of difference can the data exclude?

Primary estimand (E1). Animal-level mean of the within-session difference, between next-trial instruction separation after a light trial and after a no-light trial, of the population projection onto a frozen instruction coding direction, in fixed training-SD units. Equivalence margin proposal: ±0.10 training SD (section 6.3).

Secondary estimands (reported with intervals, no multiplicity adjustment, interpreted descriptively):
- E2: the same contrast in raw coding units.
- E3: difference in the instruction-averaged projection (history-related offset).
- E4: difference in mean delay-window firing rate of wide-spiking units (Inagaki-style mean-rate check), per unit then per animal.
- E5: next-trial behaviour: performance (correct among correct plus incorrect, as in the source), early-lick fraction, no-response fraction, and probability that the next scheduled row is a performed trial.
- E6: the E1 contrast as a percentage of the intact coding separation, only when the denominator satisfies the stability rule in 6.4.

Interpretation rule. The result is an association under the recorded two-trial sequence. The source states that trial types were randomly determined by a computer program. The sequential assignment algorithm, instruction correction rules and eligibility rules needed for the next-trial contrast are not documented in the sources read. The data show that a light trial never follows a light trial. The causal reading is therefore not upgraded unless the assignment rules are found. Missing documentation is not evidence of non-randomisation.

## 2. Sources and data

- Source experiment: Guo et al. 2017 Nature 545:181-186, doi:10.1038/nature22324, PMID 28467817. Full text read from the Europe PMC copy (PMC6431254).
- Data: DANDI:000009, version 0.220126.1903, doi:10.48324/dandi.000009/0.220126.1903, licence CC-BY-4.0 (from the saved API response of the version). Local copy of the 137 extracellular NWB files with sha256 matching the API digests (`papers/paper05_precision_causality/data/raw/.../MANIFEST_downloads.tsv`). The 36 intracellular files are not used. The 173-asset manifest and 31-subject statement are archive coverage, not the analysed cohort.
- Next-trial and trial-history literature: Inagaki et al. 2019 Nature 566:212-217 (doi:10.1038/s41586-019-0919-7, PMID 30728503; full text not accessible without a login, so the claim that it checked next-trial performance and mean firing before pooling controls is recorded as UNVERIFIED from full text); Xie et al. 2023 Neurosci Bull 39:559-575 (doi:10.1007/s12264-022-00954-2, PMID 36209314; abstract verified: ALM inactivation shortly before reward changes the next trial's anticipatory licking in an interval-timing task). Inagaki et al. 2022 Cell (PMC8990337) defines a delay coding direction from the difference of right and left mean rates over the last 600 ms of the delay, normalised.

## 3. Fixed cohort (no data-dependent choices)

Primary contrast stratum, fixed before analysis: recording region label Thalamus (left hemisphere); stimulation site left ALM (site name left-ALM); genotype Ai32 x PV-Cre; light trial = `stim_present` = 1, `photo_stim_power` = 1.5 mW, `photo_stim_period` = delay, galvo location (1.5, 2.5), `is_good` = 1. This is the stratum of 40 sessions from 7 animals (451 units) identified in the inventory. The electrode-location text of these files repeats the stimulation-site coordinates (AP 2.5, ML -1.5, DV 0), so the recording-region label and the unit coordinates are used for location. Unit coordinates (x, y, z) follow ML, minus DV, AP (inferred from the ALM units at z = 2.5 to 3.0 and the thalamic units at z = -1.2 to -2.1, matching the AP range stated in the source). This mapping is an inference, recorded as such.

Other trials in the same sessions are status O (other light: 0.788 or 0.787 mW, galvo (0.5, 0.5), sample epoch, or flagged with zero power). They are never pooled with light or no-light trials.

## 4. Trial status and history pairs

Status per row: N = `stim_present` = 0; L = primary light as above; O = any other flagged row. A row is performed if `is_good` = 1 (equal to pole-out finite, instruction label lick left or lick right). Non-performing placeholder rows have no instruction label or task events.

Active segment: rows from the first to the last performed row of a session.

A valid history triple (t-2, t-1, t) satisfies all of:
1. rows are consecutive by `id` and by time order (id difference 1, start_time increasing, stop equals the next start);
2. all three rows lie in the active segment and are performed;
3. start-to-start intervals t-2 to t-1 and t-1 to t are at most 30 s (the 99th percentile in the cohort was 13.9 s; the rule removes only session pauses);
4. trial t is N (the next trial is no-light by the target definition);
5. trial t-2 is N (matched two-back history; light never follows light, so without this the previous-light class would never contain a second-previous light trial while the comparison class would);
6. trial t-1 is L (class PL) or N (class PN).

Pairs touching an O row at t-2, t-1 or t are dropped from the primary contrast and counted. A missing row (id gap) breaks the pair; none exist in the cohort (checked).

Target definition. Primary: every performed no-light target trial regardless of outcome (correct, incorrect, early lick, no response). The next scheduled row can be a non-performed placeholder; its frequency by previous class is a selection diagnostic (E5), not a hidden exclusion.

Not adjusted for: the outcome of trial t-1, reward, timeout length, realised intertrial interval, or any other variable that follows the light. Their distributions are diagnostics. Pre-light covariates (trial position, time in session, instruction at t, session identity) enter only as balance diagnostics and one sensitivity analysis.

## 5. Measurement

5.1 Delay window (outcome-independent). Anchor: `pole_out_time` of the target trial (the end of the 1.3 s sample epoch, which is the start of the delay; the light nominally starts there). The delay is 1.30 s (cue minus pole-out) in all trials except lick-early trials, where the cue time shifts; the shortest delay in the cohort is 1.25 s. Primary window W1 = [0.65, 1.25] s after pole-out (600 ms, the late delay, ending no later than the earliest recorded go cue). The anchor does not depend on outcome. Spike count divided by 0.6 s gives the rate. Early-lick targets may contain licking before 1.25 s; this is a stated limitation and a sensitivity analysis.

5.2 Units. Primary: units labelled "Wide width spiking" in the NWB file (the source analysed wide-spiking putative thalamic neurons), with a session-wide mean rate of at least 1 spike/s in W1 over the session's performed no-light trials (condition-blind). A session needs at least 3 qualifying units. Spike-sorting quality flags beyond the cell-type label are not in the files (not available); this is recorded as a limitation. The population of a session is analysed as recorded simultaneously; populations are never combined across sessions.

5.3 Cross-fitting. Active-segment trial positions of a session are split into K = 5 contiguous blocks of equal trial count. For test block b: test targets are trials in block b whose t-2 and t-1 also lie in block b; training trials are in the other blocks and farther than 2 positions from block b's edges (purge). Axes are therefore trained only on independent blocks, and no trial contributes to both the axis and a scored contrast.

5.4 Coding direction (per session and fold). Training set: performed no-light trials whose previous row is performed and N (reference condition), instruction label L or R, in training blocks outside the purge zone. Minimum 20 training trials per instruction, otherwise the fold is skipped and logged. Rates are z-scored per unit with training mean and SD. d_i = mean z of instruction R minus instruction L. t_i = Welch t for unit i. Shrinkage-scaled weight w_i = d_i max(0, 1 - 1/t_i^2); axis w/||w||. Instruction is the label `type` (lick left or lick right, the pole position) and never choice or correctness. Orientation: positive means instruction R (contralateral to the left hemisphere).

5.5 Scores and units. Held-out score s = w . z using training mean and SD. Raw coding unit: s (unit-norm axis in z units). Training SD (SD_train): pooled within-instruction SD of s on the training trials of that fold. Scaled score = s / SD_train (fixed per fold). Both scales are reported.

5.6 Contrast. Within session and class c (PL or PN): D_c = mean scaled score for instruction R minus mean for instruction L (instruction-balanced by construction: each instruction averaged first). Session contrast Delta_s = D_PL - D_PN (E1; E2 from unscaled scores). Offset O_c = mean of the two instruction means; E3 = O_PL - O_PN. A session needs at least 3 trials in each of the four cells (class x instruction), otherwise it is excluded from the primary analysis and counted.

5.7 Animal level. Delta_a = sum_s n_eff,s Delta_s / sum_s n_eff,s, with n_eff,s = 1 / (1/n_PL,R + 1/n_PL,L + 1/n_PN,R + 1/n_PN,L) (the cell sizes of session s). All animals have equal weight in the cohort mean.

## 6. Inference

6.1 Independent unit: the animal. Neurons, trials, pairs and sessions are nested. The primary summary is the mean of Delta_a across animals with a t-based 95% interval (df = animals - 1), a 90% interval for the equivalence test, the exact sign-flip permutation p (smallest attainable value 2/2^n), and the individual animal values with intervals from a moving-block bootstrap within sessions (block length 10 trials, 2,000 resamples, seed 20261215) combined across sessions with the same weights. A leave-one-animal-out series reports the cohort mean after removing each animal.

6.2 Bounds. The headline result is the interval: effects larger than its limits are incompatible with the data at the stated level, given the assumptions.

6.3 Equivalence margin. Proposal ±0.10 training SD. It is not tuned to the observed interval. Justification stage, run before the history label is joined to any score: (i) intact coding separation (instruction-R minus instruction-L scaled score over all held-out no-light targets, history-blind), (ii) the placebo noise floor of the animal-level contrast (section 8), (iii) the AUC of the instruction readout. The margin is retained at ±0.10 if (i) is at least 0.5 training SD (so that 0.10 is at most about one fifth of the intact separation), and the justification text is recorded in `protocol/MARGIN_JUSTIFICATION.md`. If (i) fails, no equivalence claim is made at ±0.10 and the bounds are reported alone. The required biological and measurement justification, and the choice of margin, remain a decision for the authors; results are also shown at ±0.05 and ±0.20 as a sensitivity display, labelled as such. Equivalence is declared only if the 90% interval lies inside the margin (two one-sided tests).

6.4 Relative margin (E6). Delta_a divided by D_PN,a (intact separation in the reference class). Reported only if the cohort mean of D_PN exceeds 0.5 and every animal's D_PN exceeds 0.25 training SD (stability rule). The margin is ±10% of intact coding. Otherwise reported as not computed, with the reason.

6.5 Multiplicity. One primary estimand and one primary test (equivalence at the proposal margin). Secondary and sensitivity results are descriptive and are not adjusted.

## 7. Source benchmarks and next-trial checks

7.1 Same-trial benchmark (Guo et al.). In the same sessions: rate in [20, 120] ms after nominal onset (`pole_out_time`; laser onset is not recorded in the extracellular files), light (L) versus no-light (N) trials, correct, incorrect, early-lick and no-response rows all included, wide-spiking units with at least 5 L trials (and at least 5 N trials). Reported: fraction of control (ratio of the mean rates, unit level), fraction of units with lower rate on L trials, fraction with p < 0.05 (two-sided Welch t-test on trial counts), and the animal-level ratio. Published values: 25% of control, 190 of 201 inhibited, 139 of 201 significantly inhibited (units of the source analysis, restricted to VM/VAL by a spatial criterion that needs a VM/VAL centre not present in the files). Because the spatial criterion cannot be reproduced, and the same recordings are reused, this is a numerical re-analysis of deposited data, not an independent replication; agreement is judged by direction and by whether at least 85% of units show lower rates, with the magnitude difference reported without a pass/fail threshold. Behavioural benchmark: performance (correct among correct plus incorrect) on L versus N trials for instruction R (contralateral) and instruction L (ipsilateral), animal level, as in the source.

7.2 Next-trial checks (Inagaki-style, reimplemented on this cohort). On valid pairs: E4 and E5 as defined. These are called checks, not a replication of the source result, because cohort and analysis correspondence are not established.

7.3 Cohort overlap. The analysed sessions are a subset of the recordings behind the Guo et al. thalamic analyses. No claim of independence from that publication is made.

## 8. Negative control and calibration

8.1 Negative-control window (precedes the previous trial's intervention). W_nc = [0.3, 1.2] s after the sample-epoch pole entry (`pole_in_time`) of trial t-1: inside the sample epoch and before the earliest possible light onset. The same pipeline (own axis trained on sample-window activity with the instruction label of t-1, same cross-fitting, same units) yields the contrast between pairs whose t-1 is later L versus N. It should be zero under valid sequential assignment and valid selection; a non-zero value indicates imbalance or selection among eligible pairs. A prestimulus window of the target trial is not a negative control, because it already follows the intervention. It is reported only as a separate descriptive measure.

8.2 Label-permutation placebo (calibration of the pipeline). In each session, pair class labels are permuted within temporal blocks of 20 trials (preserving slow drift) 2,000 times; the animal-level mean and the interval procedure are repeated to give the null distribution, the false-exclusion rate of the t-interval, and the noise floor used in 6.3.

8.3 Placebo-split of reference pairs. Among PN pairs only, pseudo-classes are drawn in blocks with the same class proportion as the real PL class (500 splits). The rate at which the 95% interval excludes zero and the 90% interval falls in the margin is reported.

## 9. Fixed sensitivity set (reported in full, none is a primary result)

S1 window [0.3, 1.25] s; S2 window [0, 0.6] s; S3 window [0, 1.25] s; S4 units: all wide-spiking units regardless of rate; S5 units: all classes with rate at least 1 spike/s; S6 training on all no-light trials (any previous status); S7 training on correct trials only; S8 targets limited to correct trials; S9 targets excluding early-lick trials; S10 one-back history only (t-2 unrestricted); S11 K = 10 blocks; S12 unshrunk axis (w = d); S13 block-stratified estimator (contrast within each block then combined); S14 trial-position adjusted (scores residualised on session-centred position within instruction x class); S15 session cut: only sessions with at least 6 units; S16 inverse-variance animal weights instead of n_eff sessions weights.

## 10. Gates and stopping rules

G1 location and unit membership: recording-region label, unit coordinates and cell-type labels are present and consistent for all included sessions (met by the inventory; coordinate mapping inferred and documented).
G2 chronology: id, time order and pair rules verified for all included sessions (met by the inventory).
G3 quality flags: meaning of `is_good` resolved from the data (equals pole-out finite and an instruction label present); unit-level isolation metrics not available (recorded).
G4 sufficient animals: at least 5 animals with at least 40 eligible pairs in each class after unit and session rules. If fewer, the contrast is reported descriptively and no equivalence claim is made.
G5 readout stability: on held-out reference-class trials, the mean across animals of the instruction AUC of the scaled scores is at least 0.60 and at least 5 animals have AUC at least 0.55. If not, the coding conclusion is restricted to animals that pass, or the coding endpoint is reported as unstable and the paper's conclusion is limited to rate and behaviour checks.
G6 negative control: if the 95% interval of the negative-control contrast excludes zero, primary results are reported as possibly affected by imbalance or selection and the association framing is retained with that qualification.

## 11. Causal interpretation rules

No causal claim is made from E1 to E6. If the assignment algorithm and rules are later documented and support the two-trial contrast, the wording can be upgraded to an effect of previous-trial light on next-trial coding under the stated conditions. The estimand conditions on the next trial being no-light and performed; that conditioning is justified only relative to the assignment policy and the performed-trial selection is audited (E5).

## 12. Planned versus exploratory

Planned: sections 5 to 8 and the sensitivity set in 9. Exploratory: anything added after the freeze, labelled in `protocol/AMENDMENT_LOG.md`. Amendments after the history labels are joined to scores are labelled exploratory.

## 13. Records

Scripts in `src/` (configuration in `src/p5i_config.py`), outputs in `results/` as machine-readable tables, numbers in the manuscript from `results/result_registry.tsv`. Seeds: 20261215. AI assistance is logged in `AI_ASSISTANCE_LOG.md`. No external submission, registration, upload or contact is part of this protocol.
