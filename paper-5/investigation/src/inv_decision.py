"""Temporal readings (plan section 3), positive-control reading (section 6) and the decision gate (section 9), applied mechanically to the saved summaries.
Usage: python -I src/inv_decision.py   (after inv_summarise.py main)"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
SUM = os.path.join(ic.P5, "investigation", "results", "summary")
C = pd.read_csv(os.path.join(SUM, "decoder_cohort.tsv"), sep="\t"); A = pd.read_csv(os.path.join(SUM, "decoder_animals.tsv"), sep="\t"); PD = pd.read_csv(os.path.join(SUM, "decoder_paired.tsv"), sep="\t")
out = {}
# ---- temporal: paired differences from W1 and from DLY_ALL, thalamic cohort, E_PN, common support
sel = A[(A.cohort == "thal") & (A.evalset == "PN") & (A.support == "common")]
rows = []
for d in ic.DECODERS:
    wide = sel[sel.decoder == d].pivot(index="subject_id", columns="window", values="auc")
    for w in ic.WINDOW_ORDER:
        if w == "W1": continue
        x = (wide[w] - wide["W1"]).dropna(); st = ic.cohort_stats(x.values, 0.0); st.update(decoder=d, window=w, contrast=f"{w}-W1"); rows.append(st)
    x = (wide["DLY_ALL"] - wide["W1"]).dropna(); st = ic.cohort_stats(x.values, 0.0); st.update(decoder=d, window="DLY_ALL", contrast="DLY_ALL-W1(W1-specific reading)"); rows.append(st)
T = pd.DataFrame(rows); T.to_csv(os.path.join(SUM, "temporal_paired_vs_W1.tsv"), sep="\t", index=False)
cp = C[(C.cohort == "thal") & (C.evalset == "PN") & (C.support == "common")]
weak = bool((cp["mean"] < 0.60).all())
shift = []
for _, r in cp[cp.window != "W1"].iterrows():
    t = T[(T.decoder == r.decoder) & (T.window == r.window) & (T.contrast == f"{r.window}-W1")].iloc[0]
    if r["mean"] >= 0.60 or (t["mean"] >= 0.05 and t["lo"] > 0): shift.append((r.decoder, r.window, round(r["mean"], 3), round(t["mean"], 3), round(t["lo"], 3)))
wspec = []
for d in ic.DECODERS:
    t = T[(T.decoder == d) & (T.contrast.str.startswith("DLY_ALL-W1"))].iloc[0]
    if t["mean"] >= 0.03 and t["lo"] > 0: wspec.append(d)
out["temporal"] = dict(weak_throughout=weak, max_cohort_mean_auc=float(cp["mean"].max()), max_at=cp.loc[cp["mean"].idxmax(), ["decoder", "window"]].tolist(), temporal_shift=bool(shift), shift_cases=shift, w1_specific=bool(wspec), w1_specific_decoders=wspec,
                      windows_with_5_animals_ge055=cp[cp.n_ge055 >= 5][["decoder", "window"]].values.tolist())
# ---- decision gate (section 9): D1 or D2 satisfying (i) and (ii) in some window
gate = []
for _, r in cp[cp.decoder.isin(["D1", "D2"])].iterrows():
    i_ok = (r["mean"] >= 0.60) and (r.n_ge055 >= 5)
    pr = PD[(PD.cohort == "thal") & (PD.evalset == "PN") & (PD.window == r.window) & (PD.pair == f"{r.decoder}-D0")].iloc[0]
    ii_ok = (pr["mean"] >= 0.03) and (pr["lo"] > 0)
    gate.append(dict(decoder=r.decoder, window=r.window, mean_auc=r["mean"], n_ge055=int(r.n_ge055), crit_i=bool(i_ok), paired_vs_D0=pr["mean"], paired_lo=pr["lo"], paired_hi=pr["hi"], crit_ii=bool(ii_ok), both=bool(i_ok and ii_ok)))
G = pd.DataFrame(gate); G.to_csv(os.path.join(SUM, "decision_gate_table.tsv"), sep="\t", index=False)
out["gate"] = dict(scenario_A=bool(G.both.any()), n_candidates=int(len(G)), n_crit_i=int(G.crit_i.sum()), n_crit_ii=int(G.crit_ii.sum()))
# ---- positive control (ALM): D0 in W1
pcw = C[(C.cohort == "alm") & (C.evalset == "PN") & (C.support == "common") & (C.window == "W1") & (C.decoder == "D0")]
if len(pcw):
    r = pcw.iloc[0]; need = int(np.ceil(5 * r.n / 7))
    out["positive_control"] = dict(n_animals=int(r.n), mean_auc=float(r["mean"]), n_ge055=int(r.n_ge055), required_animals=need, recovered=bool(r["mean"] >= 0.60 and r.n_ge055 >= need))
json.dump(out, open(os.path.join(SUM, "decision_readings.json"), "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
pd.set_option("display.width", 200)
print(T[T.contrast.str.contains("W1")].round(3).head(30).to_string())
