# Protocol: transfer of ion-selectivity inference across natural channelrhodopsin lineages

Written 15 December 2026, before any label verification, alignment, split or performance run for this question. Rules below are frozen. Implementation fixes (a crash, a changed URL) are allowed only if the rule is unchanged and the fix is logged in ANALYSIS_LOG.md. No threshold, split, baseline, metric, exclusion or decision rule may change after a result is seen. Every outcome is reported, including failed gates.

Exposure declared in advance: while scoping, the catalogue's raw current annotations were counted (64 anion, 43 cation, 6 potassium, 22 + 21 bracketed inferred, 49 no photocurrent, 3 generic), cross-tabulated with the catalogue's own group names, and 13 eligible rows were seen to lack a taxonomic group. No classifier, alignment-based distance or held-out error had been computed.

## Question

When a natural channelrhodopsin comes from a lineage excluded from training, how reliably do sequence homology and established selectivity motifs predict experimentally measured broad anion versus cation selectivity?

Estimand: classification error among eligible, experimentally assayed natural proteins under the stated holdout design. It is not error across all natural proteins. Unmeasured catalogue entries are used only to describe how far they lie from labelled proteins; their inferred labels are never evaluation truth.

## Data (frozen)

- Catalogue: Zenodo 10.5281/zenodo.15044377 version 2.0, file Channelrhodopsins_Updated_List.xlsx (SHA-256 fe45e34b2398b93ea8c4686bf274a960c20c7c8c945c2e188ba4ca06d8b34c85), sheet `full_channelrhodopsins` (639 complete-domain rows). Other sheets are used only as sources of sequences to document, never for labels.
- Sequence: the `Rhodopsin domain sequence` column, upper-cased. Whole-protein sequence is used only for reference numbering.
- Candidate labels: rows whose `Currents` field is exactly `anion channel`, `cation channel` or `potassium channel`. Bracketed entries (`[anion] channel`, `[cation] channel`), generic `channel`, `no photocurrents`, and blanks are never labels. Expected count 113 (64, 43, 6). A different count is reported and is a failed gate G1.
- Binary endpoint: anion versus cation. Potassium channels are cation for the primary endpoint when the verified assay supports a cation-permeable channel. The potassium subclass is a separate descriptive result.
- Natural versus engineered: every labelled row is checked for engineered or chimeric constructs. Engineered constructs are excluded from the endpoint and listed.

## Label verification (frozen)

For every candidate row, every DOI in `Currents reference` is retrieved (Europe PMC full text, bioRxiv full text or publisher open full text; the retrieval route and outcome are logged per DOI). Text passages that mention the protein symbol, any alias in `Symbol`, or any accession in `Constructs`, together with selectivity vocabulary (anion, cation, chloride, Cl, sodium, potassium, proton, reversal potential, permeability, ion substitution), are extracted automatically. The extraction is a screening aid; the verification decision for each row is made by reading the extracted passages (AI-assisted reading by the analyst; no independent human reviewer has checked it, and the paper says so).

Categories, assigned per protein-source pair, then per protein:
- E (experimental, direct): the source reports its own measurement for this protein (reversal-potential shift on ion substitution, relative permeability, or explicit ion-dependence of photocurrent) that supports the catalogue label.
- S (statement): the source states the class for this protein without describing its own measurement (for example reporting another study's result).
- X (contradiction): the source supports a different broad class than the catalogue.
- N (not found): source retrieved but no passage about this protein, or source not retrievable.

Protein-level status: `verified_E` if any source is E and none is X; `verified_S` if no E and any S and no X; `contested` if sources conflict (E/S for one class and X or opposing E/S for the other); `unverified` otherwise. Contradictory assay reports are retained in the provenance table with their ionic conditions where stated, never merged.

Primary label set P: `verified_E` plus `verified_S` natural proteins. Sensitivity sets: E only; P plus unverified catalogue labels ("catalogue-trust"); P minus potassium entries.

## Execution gates (analysis does not proceed to claims unless they hold)

- G1. Catalogue counts match the expected 639/64/43/6.
- G2. P contains at least 60 proteins, at least 20 per class, from at least 8 distinct source studies, with at least 5 taxonomic lineages (below) each containing 3 or more proteins of P.
- G3. Alignment round-trips to the input sequences and the CrChR2 reference residues at positions 83, 90, 97, 101, 123 are E and position 253 is D in the numbering of UniProt Q8RUT8 (required to apply the motif rules).
- G4. Every split satisfies the independence rules below (checked by assertion: no duplicate group, no engineered derivative, and for leave-study-out no shared citation, crosses train and test).
- G5 (clade-reduction diagnostic, reported, not blocking): after removing Cryptophyceae and Chlorophyta proteins from the test set, fewer than 15 proteins or fewer than 5 of either class would make held-out performance a statement about the cryptophyte-ACR versus green-algal-CCR contrast only; if so the paper says so.
If G2 fails the biological question is revised before any evaluation (see manuscript wording in that case).

## Alignment and clusters (frozen)

- MAFFT L-INS-i (`--localpair --maxiterate 1000 --amino`) on all 639 domains; version pinned and logged. Sensitivity alignment: MAFFT `--auto`.
- Identity between two sequences: matches over columns where both are non-gap, required overlap at least 70 percent of the shorter sequence's residues; otherwise undefined (treated as no information).
- Lineage (primary partition): the first token of the catalogue `Taxonomic group` before the colon, i.e. Viridiplantae, Cryptista, Stramenopiles, Alveolata, Haptophyta, Ancyromonadida, Giant viruses, Provora, Opisthokonta, Fungi. Where the field is blank, the NCBI Taxonomy lineage of the catalogue `Species` string is retrieved and mapped to the same set; unresolved rows form lineage `unassigned` and are never held out as a lineage (they remain in training and appear in the leave-study-out and identity-pruned analyses). Lineage is blind to labels. The catalogue fields `ChR supergroup` and `ChR group` encode anion/cation function and are never predictors, splits, or ground truth.
- Sequence clusters (sensitivity partition): single-linkage at 40 percent identity on the alignment, blind to labels.
- Duplicate groups: domain sequences identical, or at least 95 percent identical (sensitivity 90 and 99), are one group and are never separated by a split.

## Methods compared (frozen)

All use only training-fold proteins to set anything; none sees test labels or test lineage.

- B1 nearest labelled neighbour: label of the training protein with the highest identity. Ties across classes: the class with larger summed identity among tied neighbours; exact remaining ties count as undetermined (an error).
- B2 distance-weighted homology: score = sum over training proteins of w times (+1 anion, -1 cation), w = max(identity - 0.20, 0) squared. Positive score predicts anion. If every w is zero the protein is `unsupported` (abstention), reported separately and counted as an error in the conservative total.
- B3 sourced motif rules, evaluated on CrChR2 reference numbering (Q8RUT8), mapped through the alignment:
  - M1 (central-gate glutamate): residue at position 90 acidic (D or E) predicts cation, otherwise anion. Sources: neutralizing or charge-inverting this position converts a cation channel to an anion channel (Wietek et al. 2014, doi 10.1126/science.1249375; Berndt et al. 2014, doi 10.1126/science.1252367); the corresponding gating glutamate is neutralized in GtACR1 (Kim et al. 2018, doi 10.1038/s41586-018-0511-6).
  - M2 (pore carboxylates): number of acidic residues at CrChR2 positions 83, 90, 97, 101, 123 and 253 (equivalent to C1C2 Glu122, Glu129, Glu136, Glu140, Glu162, Asp292 listed as pore-lining carboxylates in Kim et al. 2018); three or more predicts cation, otherwise anion. The positions are from the source; the majority threshold is specified here, not taken from the source.
  - Gap or missing residue at a rule position is scored as non-acidic.
  - Rule-development proteins: CrChR2 (CHR00340) and GtACR1 (CHR00039), the proteins whose behaviour defines the cited findings, and any protein whose wild type is characterized in the main text of the three source papers and present in the catalogue. They are excluded from confirmatory rule testing; M1 and M2 are shown with and without them and labelled retrospective in either case, because other published development observations may exist.
- B4 training-reconstructed single-column rule: in each training set, for every alignment column with at most 20 percent gaps among training proteins, residue-to-class lookup (majority class per residue; unseen residue gets the training majority class); the column with the highest training balanced accuracy is chosen, ties to the lowest column index.
- C1 statistical classifier (must earn its place): L2-regularized logistic regression on one-hot residues of columns with at most 20 percent gaps in training, balanced class weights, C in {0.01, 0.1, 1, 10} chosen by inner leave-lineage-out within training. It earns its place only if its held-out balanced error, pooled across supported leave-lineage-out folds, is at least 0.05 lower than the best of B1 to B4, and it is not worse than that baseline in more than half of supported folds; otherwise it is reported as not adding value.

## Evaluations (frozen)

All splits keep duplicate groups together and engineered derivatives out.

- E1 leave-lineage-out (primary): each lineage with at least one P protein is a test fold; all other P proteins are training.
- E2 leave-source-study-out: for each study S (DOI) that is a source of at least 2 P proteins, test = proteins citing S; training = proteins citing no test-fold study of S (a protein citing S is never in training for S).
- E3 identity-pruned leave-one-out: each P protein tested alone; training removes proteins in its duplicate group and every training protein with identity at or above t, for t in {0.90, 0.70, 0.50, 0.40, 0.30}. This estimates error as a function of distance to the nearest labelled neighbour.
- E4 random optimism diagnostic: 20 repeats of stratified 5-fold, duplicate groups kept together. Shown only as a diagnostic.
- E5 sequence-cluster-out (sensitivity): same as E1 with the 40 percent clusters as folds.

Supported task: a fold is evaluated only if training has at least 5 proteins of each class. Otherwise "unsupported task" is reported with the training class counts and no two-class number is computed. Balanced error is computed only when the test fold contains both classes; otherwise class-specific error only.

## Outcomes and uncertainty (frozen)

- Per fold and per method: n test, n anion, n cation, class-specific error, balanced error when defined, unsupported/abstention count, identity to nearest training protein (distance to support, descriptive support threshold 0.40 for the figures only).
- Pooled error across held-out proteins and the lineage-macro mean over supported folds.
- Uncertainty: per-group results are primary. Pooled summaries carry a study-cluster bootstrap interval (resample source studies, 2000 draws, seed 20261215) and a naive Wilson interval; the paper states that both understate lineage-level uncertainty and that, with fewer than 10 lineages, no population-level interval is claimed.
- Coverage of natural diversity: for each of the 639 catalogue domains not in P, the maximum identity to any P protein, summarized by lineage and by catalogue group (group name used only to describe, never as a predictor). Unlabelled entries receive no predicted label in any result.
- Sensitivity (all reported): duplicate threshold 90/95/99; label sets (E only, catalogue-trust, minus potassium); dropping each study that contributes more than 10 proteins in turn; MAFFT `--auto`; sequence-cluster partition; support floor in B2 (0.15 and 0.25); k-neighbour variants are not used.
- Potassium subclass: descriptive only; the six entries get their nearest labelled neighbours and motif values, and no multiclass predictor is fitted.

## Claims allowed

A result is reported as bounded-neighbourhood accuracy, a genuine out-of-lineage failure, or robust transfer according to the pre-stated outputs, not assumed. Cation conduction is not renamed neuronal excitation. The study cannot establish why historical research concentrated on any lineage.

## Related-work check (before freeze)

The structural preprint with DOI 10.64898/2026.12.10.772807 (Tajima et al., bioRxiv, 11 December 2026) was retrieved. Its abstract describes functional characterization of 14 channelrhodopsins and cryo-EM structures of 10, with discussion of structural determinants of selectivity; it states no sequence-based predictive or holdout evaluation. Only the abstract and front matter were obtainable; full-text overlap was not cleared and the paper will say so.
