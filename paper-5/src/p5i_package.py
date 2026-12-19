"""Assemble the author package (public supplement; no raw data, no caches, no internal reviews). python -I src/p5i_package.py"""
import os, sys, zipfile, hashlib, datetime as dt
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, ".."))
INCL = ["manuscript/main.tex", "manuscript/main.pdf", "manuscript/refs.bib", "manuscript/references.tex", "manuscript/numbers.tex", "manuscript/table_animals.tex", "manuscript/table_sensitivity.tex", "manuscript/table_loao.tex", "manuscript/table_flow.tex", "manuscript/table_history.tex", "manuscript/table_lagmatched.tex", "manuscript/table_respecified.tex", "manuscript/table_bootsens.tex", "submission/clean_run_check.txt",
        "literature/reference_verification.tsv", "literature/citation_claim_support.tsv", "submission/CLAIM_EVIDENCE_PAPER.tsv", "submission/COVER_LETTER_draft.md", "submission/JOURNAL_REQUIREMENTS_PLOS_ONE.md"]
DIRS = ["protocol", "src", "tests", "results", "figures"]
SKIP_SRC = ("probe_", "q1", "q2", "q3", "q4", "xml_text")
README = """# Author package: previous-trial photoinhibition and next-trial thalamic instruction coding

Contents: manuscript source and PDF; figures (PDF, 300 dpi PNG); frozen protocol, amendment log and margin justification; analysis code (`src/`); unit tests (`tests/`); saved outputs (`results/`, including `result_registry.tsv` that traces every number in the text to a script, an output field and a file hash, and `results/data_manifest/nwb_assets_manifest.tsv`, the pinned list of the 137 archive assets with their asset identifiers and SHA-256 digests); the registry helper (`tools/result_registry.py`); reference verification tables; claim-evidence table; journal requirements note; cover-letter draft; the log of a clean re-run (`submission/clean_run_check.txt`).

Not included: the raw NWB files (public: DANDI:000009, version 0.220126.1903, DOI 10.48324/dandi.000009/0.220126.1903, CC-BY-4.0; 137 extracellular files used; 40 of them form the primary cohort), internal review records, caches.

Reproduce (Python 3.12.0, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, h5py 3.16.0, pynwb 4.2.0, matplotlib 3.11.2; seed 20261215):
1. Download the 137 extracellular files of the archive version above; check them against the pinned list with `python -I src/p5i_manifest.py verify <raw dir>` (looks for `<raw dir>/<subject folder>/<file>.nwb`, the layout of the archive; flat folders are not accepted; writes `results/data_manifest/nwb_verify.tsv`, exits 1 on any missing file or mismatch; `src/p5i_manifest.py create <download table> <raw dir>` rebuilds the list from a download table). The one archive digest that the retrieved asset record lacked was taken from the version-tagged DANDI metadata record (column `archive_digest_source`).
2. Set `P5I_RAW` to the directory that holds the files (one folder per subject, as in the archive: `<P5I_RAW>/<subject folder>/<file>.nwb`; a missing or empty directory stops the run) and run `python -I src/p5i_run_all.py` (inventory, trial histories, history-blind readout, history-joined analyses, checks, time course, rate sensitivity, the review-round analyses, the stored-spike-interval and timing checks, the re-specified readout with its bootstrap sensitivity, and the manifest verification; every step must exit 0 or the run stops; about 10 minutes on a 2-core laptop CPU, 8 GB of memory is enough). `python -I src/p5i_run_all.py --full` additionally regenerates the figures, rebuilds the manuscript (needs `TECTONIC`) and runs the unit tests.
3. Without `--full`: run `python -I src/p5i_figures.py`, then `python -I src/p5i_register.py` (re-registers every number; it fails if an output is missing) and `python -I src/p5i_tables.py`.
4. Set `TECTONIC` to a tectonic executable and run `python -I src/p5i_build.py` to rebuild `manuscript/main.pdf` (it re-registers the numbers, regenerates the tables and builds the reference list from `manuscript/refs.bib`; it does not regenerate the figures, which `python -I src/p5i_figures.py` does in step 3 and `--full` does before the build). The build calls Tectonic with `--only-cached`, so the TeX support files it needs must already be in Tectonic's local bundle cache (they are after one earlier Tectonic run with network access on a document using the same packages: `geometry`, `graphicx`, `booktabs`, `amsmath`, `hyperref`, `url`, `microtype`, `setspace`); otherwise compile `manuscript/main.tex` twice with any LaTeX distribution that has these packages. All numbers and tables used by `main.tex` are already in the package (`manuscript/numbers.tex`, `table_*.tex`).
5. Run `python -I tests/test_p5i.py` (needs the saved outputs) and, to check a re-run against the saved outputs, `python -I src/p5i_compare_runs.py results <rerun>/results`.
`tools/result_registry.py check --paper-dir .` verifies that every registered number still matches its output file.

Legacy field names: `results/endpoint/placebo_summary.json` and the stage-B result tables keep the names `p_perm`, `false_exclusion_rate_95CI`, `equivalence_rate_at_margin` and `equivalent`. For the label-permutation and pseudo-class draws these are summaries of artificial-label sequences (blocks of 20 consecutive scored targets within a session; the draws create previous-light labels on trials that never followed light), not calibration of the design, a permutation test or power; the manuscript does not use them inferentially. `equivalent` in the sensitivity tables flags whether the 90% interval lies inside the proposed (unjustified) margin and is not an equivalence claim.

Observation coverage: in the trials with at least 200 spikes the last stored spike lies 4.99-5.49 s after the trial start (1st percentile 5.26 s; `results/respecified/stored_interval_check.json`); the files carry no per-trial or per-unit observation interval and the frozen counter divides the spikes found in a window by its nominal duration, so unrecorded time counts as silence; the re-specified readout (`results/respecified/`) treats windows beyond 5.25 s as missing instead of zero and applies the unit rate screen inside the training partition (a variant with a 4.98 s horizon is also saved). The horizon is an empirical rule chosen once from the pooled spike record of all sessions, not an observation interval recorded for each trial or unit, and the time courses, leave-one-animal-out series and the 16 sensitivity analyses use the frozen counter. `mean_units_per_session` in the variant table is a pre-fit availability count for the training-screen variants, not the number of units fitted in a fold. The frozen specification is kept as the primary result and the variants are reported beside it.

The frozen protocol (`protocol/PROTOCOL_v1.md`, hash-pinned, not edited) names an earlier internal archive of the same dataset by its folder name; that archive is not part of this package.

Placeholders for the authors: author list, funding, competing interests, acknowledgments, code-repository identifier, final AI-use wording. Analysis, figures and drafting were AI-assisted, including automated AI review rounds; no independent human review has taken place.
"""
out = os.path.join(P, "submission", "author_package_inter_trial_persistence.zip"); files = []
for f in INCL: files.append(f)
for d in DIRS:
    for r, ds, fs in os.walk(os.path.join(P, d)):
        ds[:] = [x for x in ds if x != "__pycache__"]
        for fn in fs:
            rel = os.path.relpath(os.path.join(r, fn), P).replace("\\", "/")
            if d == "src" and fn.startswith(SKIP_SRC): continue
            if rel.endswith(".pyc"): continue
            files.append(rel)
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr("README_PACKAGE.md", README)
    z.write(os.path.abspath(os.path.join(P, "..", "..", "shared", "methods", "result_registry.py")), "tools/result_registry.py")
    lines = []
    lines.append(f"{hashlib.sha256(README.encode('utf-8')).hexdigest()}  README_PACKAGE.md")
    lines.append(f"{hashlib.sha256(open(os.path.join(P, '..', '..', 'shared', 'methods', 'result_registry.py'), 'rb').read()).hexdigest()}  tools/result_registry.py")
    for rel in sorted(set(files)):
        p = os.path.join(P, rel); z.write(p, rel); lines.append(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {rel}")
    z.writestr("SHA256SUMS.txt", "\n".join(lines) + "\n")
print(out, len(files), "files", round(os.path.getsize(out) / 1e6, 2), "MB")
