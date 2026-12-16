# Amendment 1 to protocol/selectivity_transfer.md

Written 15 December 2026, after label verification and alignment (Kaggle jobs optoevolution-selectivity-labels v3 and optoevolution-selectivity-align v1) and **before any held-out evaluation, baseline prediction or error value was computed**. The parent protocol was frozen with SHA-256 2a5f46911397cdfbdbf61baf7922f33b49058fc0d6dde9b4e76388ab4c70c4ac. Every change below is a response to something read in a source or seen in the label-distribution table, not to any performance result. The parent protocol text is not edited; this file supersedes it only where stated.

## What was learned that the parent protocol did not know

1. **E90 is not a natural-sequence discriminator.** Govorunova et al. 2017 (doi 10.1038/srep43358, paragraphs 9 and 16 of the retrieved text) state that the position corresponding to Glu90 of CrChR2 "is present in all natural ACRs", that replacing the GtACR1 homolog (Glu68) with Gln or Lys leaves anion selectivity unchanged, and that the three positions homologous to Glu83, Glu97 and Glu101 are non-carboxylic in nearly all confirmed ACRs. Govorunova et al. 2021 (doi 10.1128/mBio.01656-21, paragraph 42) restate that this Glu is conserved in most ACRs except those from prasinophytes and Labyrinthulea. The parent rule M1 (acidic residue at position 90 predicts cation) therefore rests on engineering experiments in cation-channel backgrounds (Wietek 2014, Berndt 2014), not on a published natural-sequence diagnosis. M1 is **kept as frozen and reported**; the paper describes it as a rule whose published basis is engineering and whose expected failure on natural anion channels follows from the sources above.
2. **A sourced rule that does state a natural-sequence diagnosis exists.** Govorunova 2017 (paragraph 10) lists Glu83, Glu97 and Glu101 as positions that are non-carboxylic in nearly all natural ACRs, with ZipACR as a stated exception at position 101.
3. **Proton-selective channels are labelled "cation channel" in the catalogue.** Govorunova 2021 (paragraph 17) reports that CtCCR, MsCCR and CsCCR are H+-selective with negligible permeability for metal cations and Cl-.
4. **One catalogue label contradicts its own cited source.** Catalogue record CHR01110 (symbol NlACR, Nutomonas longa) is labelled anion channel; the cited paper (Govorunova et al. 2025, doi 10.1101/2025.02.24.639930, paragraphs 5 and 23) names this protein NlCCR and states that it does not conduct anions and is permeable to Na+.
5. **Some species strings are flagged as contamination** in the catalogue; the true lineage of those sequences is unknown.
6. **The lineage-coverage component of gate G2 is not met.** With the verified set (below), four lineages contain three or more primary-set proteins (Cryptista, Viridiplantae, Stramenopiles, Alveolata); the parent gate required five.

## Changes (all made before any evaluation)

A1. **Label categories.** The parent categories E, S, X, N are refined with G (group-level): the retrieved source text states a measured class for a named set that the catalogue assigns the protein to, but does not name the protein (figure- or supplement-only). Protein status is `verified_E`, `verified_S`, `group_level`, `contested`, `contradicted` or `unverified`. The primary set P remains `verified_E` plus `verified_S`, exactly as in the parent protocol. A new sensitivity set adds `group_level` proteins ("P+G").

A2. **Source citations for leave-study-out.** For independence in E2, a protein counts as citing every study in its catalogue `Currents reference` field, whether or not that study verified it. The parent text said "citing"; this removes any ambiguity. Studies for the gate count and the bootstrap clusters use the verifying source only.

A3. **New sourced rule M2b** (Govorunova 2017, paragraph 10): number of acidic residues (D or E) at CrChR2 positions 83, 97 and 101; two or more predicts cation, otherwise anion. The majority threshold is specified here, not in the source. Gap or missing residue is non-acidic. M2b is a baseline in addition to M1 and M2.

A4. **Rule-development proteins** extend to every catalogue protein whose wild type is characterized in the main text of Govorunova 2017 (the source of M2b and of the analysis of 20 ACRs), in addition to CrChR2 and GtACR1 from the parent protocol, and GtACR2. Rules M1, M2 and M2b are reported confirmatory (without development proteins) and retrospective (with them).

A5. **Contaminant lineage.** Rows whose catalogue species string contains the word "contamination" are assigned lineage `unassigned`, overriding the NCBI-taxonomy fill, because the host organism is not the source of the gene.

A6. **Sensitivity sets added:** `noKH` (excludes potassium and proton-subclass entries) and `P+G`.

A7. **Gate G2, lineage criterion.** Frozen criterion: at least five lineages with three or more primary-set proteins. Observed: four. The frozen gate is therefore **reported as not met**. The other G2 components (at least 60 proteins, 20 per class, 8 verifying sources) are checked as frozen. The evaluation proceeds under the following restriction, decided before any result: lineage-level conclusions are descriptive and per lineage; no pooled out-of-lineage error is described as an estimate for natural channelrhodopsins in general; folds with fewer than three test proteins are reported as single observations. The manuscript states that the gate was not met and that this amendment was made.

A8. **Engineered flag.** The keyword screen flagged B1ChR2 (CHR01023) because its comment reads "A variant of 1KP_LLXJ_2042068 w/o premature stop-codons"; reading the comment shows a natural transcript with a repaired stop codon, not an engineered construct. It is retained and listed.

## Not changed

Data, endpoint, alignment, identity definition, clusters, duplicate rule, B1, B2, B4, C1 and their parameters, E1 to E5 definitions, supported-task rule, uncertainty procedure, sensitivity list (except A6) and the claims language are as frozen.
