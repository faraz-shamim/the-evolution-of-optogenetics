# The Evolution of Optogenetics

Research code accompanying a six-paper investigation into
the evolution and development of optogenetics.

## Paper 1 — Channelrhodopsin selection and research history

This directory contains the analysis scripts supporting the
investigation of historical channelrhodopsin selection.

### Contents

- workflows/kaggle/ — Computational research workflows
- workflows/local/ — Local analysis and literature review scripts
- DATA_MANIFEST.tsv — Original data sources and checksums

### Reproducibility

The analyses use public biological databases and published
supplementary materials. Some workflows require external
datasets, Kaggle inputs and intermediate analysis outputs.

Additional materials will accompany the research series.

### Ion-selectivity transfer analysis

Plan, code and inputs for the manuscript "Inferring ion selectivity across natural channelrhodopsin lineages"
(anion versus cation conduction, evaluated by leave-lineage-out and related designs).

- `protocol/selectivity_transfer.md`, `protocol/selectivity_transfer_amendment_1.md` — analysis plan and Amendment 1,
  written before any held-out error was computed (S2 File of the manuscript).
- `workflows/kaggle/sel_labels`, `sel_align`, `sel_eval`, `sel_report` — label retrieval, alignment, evaluation and
  reporting; run on Kaggle in this order.
- `workflows/local/adjudicate_labels.py`, `review_summaries.py` — label adjudication and re-aggregation of the archived outputs.
- `workflows/local/paper1_final_review_01` to `06` — post hoc sensitivity analyses added in response to review, run
  locally on the archived alignment, identity matrix and predictions. Step 01 reruns the primary leave-lineage-out
  analysis and compares it with the archived predictions; steps 02 to 06 write to `results/selectivity/final_review/`.
  Step 05 takes an output directory and the optional argument `relabel`.
- `results/selectivity/` — the inputs that these scripts read and the archived evaluation outputs
  (`dataset_verified`, `kaggle_align`, `kaggle_eval`, `kaggle_labels/source_retrieval.tsv`, `labels`, `review_summaries`).

The per-protein accession, construct and assay table and the result tables are S1 and S3 Files of the manuscript.
Run the local scripts from this directory, for example
`python -X utf8 -I workflows/local/paper1_final_review_01_reproduce.py` (requires NumPy and scikit-learn).
