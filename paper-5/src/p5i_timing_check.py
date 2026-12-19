"""Recorded timing of the cohort rows (from the derived trial table; no spike data). Checks nominal task durations used in the text.
Run: python -I src/p5i_timing_check.py"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np, pandas as pd
t = pd.read_csv(os.path.join(HERE, "..", "results", "pairs", "trials_status.tsv.gz"), sep="\t", low_memory=False)
P = t[t.performed & t.active].copy()
P["delay"] = P.cue_start_time - P.pole_out_time
ne = P[P.response != "early lick"]; el = P[P.response == "early lick"]
V = t[t.hist_class.isin(["PL", "PN"])].copy()
V["base_start"] = V.pole_in_time - 0.5 - V.start_time
out = dict(delay_nonearly_min=float(ne.delay.min()), delay_nonearly_max=float(ne.delay.max()), delay_nonearly_median=float(ne.delay.median()), n_nonearly=int(len(ne)),
           delay_early_min=float(el.delay.min()), delay_early_median=float(el.delay.median()), n_early=int(len(el)),
           pole_in_after_start_median=float((P.pole_in_time - P.start_time).median()), pole_out_after_start_median=float((P.pole_out_time - P.start_time).median()),
           baseline_start_min=float(V.base_start.min()), baseline_start_max=float(V.base_start.max()), n_valid_targets=int(len(V)))
json.dump(out, open(os.path.join(HERE, "..", "results", "respecified", "timing_check.json"), "w"), indent=1)
print(out)
