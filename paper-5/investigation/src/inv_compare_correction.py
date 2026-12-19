"""Before/after comparison for the nesting correction of D1 (deviation D3 in PLAN_DEVIATIONS.md).
Compares results/precorrection/{decoding,summary} with the regenerated results/{decoding,summary}; writes CORRECTION_V01_BEFORE_AFTER.md and
results/summary/correction_comparison.json. Usage: python -I src/inv_compare_correction.py"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
INV = os.path.join(ic.P5, "investigation"); OLD = os.path.join(INV, "results", "precorrection"); NEW = os.path.join(INV, "results")
out, md = {}, []

# 1. scores: D0 and D2 must be identical, D1 differs only through the selected penalty
tot = {d: dict(n=0, changed=0, maxdiff=0.0) for d in ic.DECODERS}; files = 0
for f in sorted(os.listdir(os.path.join(NEW, "decoding"))):
    if not f.startswith("pred_"): continue
    a = pd.read_csv(os.path.join(OLD, "decoding", f), sep="\t"); b = pd.read_csv(os.path.join(NEW, "decoding", f), sep="\t"); files += 1
    k = [c for c in ("session", "pos", "decoder", "rep") if c in a.columns]
    assert len(a) == len(b), f"row count changed in {f}"
    m = a.merge(b, on=k, suffixes=("_o", "_n"))
    assert len(m) == len(a), f"keys changed in {f}"
    for d in ic.DECODERS:
        x = m[m.decoder == d]
        if not len(x): continue
        diff = np.abs(x.score_o.values - x.score_n.values)
        tot[d]["n"] += int(len(x)); tot[d]["changed"] += int((diff > 1e-9).sum()); tot[d]["maxdiff"] = max(tot[d]["maxdiff"], float(np.nanmax(diff)))
out["files_compared"] = files; out["scores"] = tot
md.append(f"## 1. Scores ({files} prediction files, thalamus and left ALM, all modes)\n\n| Decoder | Scores compared | Scores changed | Maximum absolute change |\n|---|---|---|---|")
for d in ic.DECODERS: md.append(f"| {d} | {tot[d]['n']:,} | {tot[d]['changed']:,} ({100*tot[d]['changed']/max(tot[d]['n'],1):.1f}%) | {tot[d]['maxdiff']:.3g} |")
md.append("\nD0 and D2 have no inner selection and are unchanged; in D1 only the selected penalty can differ, because the final model is fitted on the outer training set as before.\n")

# 2. cohort AUCs, D1, evaluation set PN, common support
co, cn = pd.read_csv(os.path.join(OLD, "summary", "decoder_cohort.tsv"), sep="\t"), pd.read_csv(os.path.join(NEW, "summary", "decoder_cohort.tsv"), sep="\t")
sel = lambda C, coh: C[(C.cohort == coh) & (C.evalset == "PN") & (C.support == "common") & (C.decoder == "D1")].set_index("window")
rows = []
for coh in ("thal", "alm"):
    o, n = sel(co, coh), sel(cn, coh)
    for w in ic.WINDOW_ORDER:
        if w in o.index and w in n.index: rows.append(dict(cohort=coh, window=w, before=float(o.loc[w, "mean"]), after=float(n.loc[w, "mean"]), n55_before=int(o.loc[w, "n_ge055"]), n55_after=int(n.loc[w, "n_ge055"])))
R = pd.DataFrame(rows); out["d1_cohort_means"] = rows
out["d1_max_abs_change_in_mean"] = float((R.after - R.before).abs().max())
md.append("## 2. D1 cohort mean AUC by window (targets after a no-light trial; common support)\n\n| Cohort | Window | Before | After | Animals at or above 0.55 (before, after) |\n|---|---|---|---|---|")
for _, r in R.iterrows(): md.append(f"| {r.cohort} | {r.window} | {r.before:.3f} | {r.after:.3f} | {r.n55_before}, {r.n55_after} |")
md.append(f"\nLargest absolute change in a D1 cohort mean: {out['d1_max_abs_change_in_mean']:.4f}.\n")

# 3. decision gate and readings
go = json.load(open(os.path.join(OLD, "summary", "decision_readings.json"))); gn = json.load(open(os.path.join(NEW, "summary", "decision_readings.json")))
out["gate_before"], out["gate_after"] = go["gate"], gn["gate"]
md.append("## 3. Decision gate\n\n| | Candidates | Meeting criterion (i) | Meeting criterion (ii) | Scenario A |\n|---|---|---|---|---|")
for nm, g in (("Before", go["gate"]), ("After", gn["gate"])): md.append(f"| {nm} | {g.get('n_candidates')} | {g.get('n_crit_i')} | {g.get('n_crit_ii')} | {g.get('scenario_A', g.get('scenario_a', 'n/a'))} |")
md.append(f"\nTemporal readings before: {json.dumps(go['temporal'])}; after: {json.dumps(gn['temporal'])}. Positive control before: {json.dumps(go.get('positive_control'))}; after: {json.dumps(gn.get('positive_control'))}.\n")

# 4. population size
def slopes(path):
    return pd.read_csv(path, sep="\t")
so, sn = slopes(os.path.join(OLD, "summary", "size_slope_thal.tsv")), slopes(os.path.join(NEW, "summary", "size_slope_thal.tsv"))
a_o, a_n = slopes(os.path.join(OLD, "summary", "size_slope_alm.tsv")), slopes(os.path.join(NEW, "summary", "size_slope_alm.tsv"))
rows = []
for coh, o, n in (("thal", so, sn), ("alm", a_o, a_n)):
    for _, r in n.iterrows():
        q = o[(o.window == r.window) & (o.decoder == r.decoder)]
        if len(q): rows.append(dict(cohort=coh, window=r.window, decoder=r.decoder, before=float(q["mean"].iloc[0]), after=float(r["mean"]), lo_after=float(r.lo), hi_after=float(r.hi), nsess_before=int(q.n_sessions.iloc[0]), nsess_after=int(r.n_sessions)))
S = pd.DataFrame(rows); out["size_slopes"] = rows
md.append("## 4. Population size: within-session slope of AUC per doubling of the units\n\n| Cohort | Window | Decoder | Before | After (95% interval) | Sessions (before, after) |\n|---|---|---|---|---|---|")
for _, r in S.iterrows(): md.append(f"| {r.cohort} | {r.window} | {r.decoder} | {r.before:+.4f} | {r.after:+.4f} ({r.lo_after:+.4f} to {r.hi_after:+.4f}) | {r.nsess_before}, {r.nsess_after} |")
md.append("")

# 5. choice readings
rows = []
for sfx, coh in (("", "thal"), ("_alm", "alm")):
    co_ = json.load(open(os.path.join(OLD, "summary", f"choice_readings{sfx}.json"))); cn_ = json.load(open(os.path.join(NEW, "summary", f"choice_readings{sfx}.json")))
    from collections import Counter
    rows.append(dict(cohort=coh, before=dict(Counter(v["reading"] for v in co_.values())), after=dict(Counter(v["reading"] for v in cn_.values())),
                     changed=[k for k in cn_ if cn_[k]["reading"] != co_.get(k, {}).get("reading")]))
out["choice_readings"] = rows
md.append("## 5. Instruction versus choice readings\n")
for r in rows: md.append(f"- {r['cohort']}: before {r['before']}; after {r['after']}; readings that changed: {r['changed'] or 'none'}")
md.append("")

json.dump(out, open(os.path.join(NEW, "summary", "correction_comparison.json"), "w"), indent=1, default=str)
head = ("# Before/after comparison for the nesting correction of D1 (deviation D3)\n\nGenerated by `src/inv_compare_correction.py` from `results/precorrection/` (outputs of the first implementation, retained with digests) and the regenerated `results/`. "
        "Scope: the unit screen, the population-size draw and the standardisation of D1 are now computed inside each inner training split (`inv_core.inner_features`); nothing else changed (D0, D2, windows, sizes, seeds, thresholds, the frozen primary analysis).\n\n")
open(os.path.join(INV, "CORRECTION_V01_BEFORE_AFTER.md"), "w", encoding="utf-8").write(head + "\n".join(md) + "\n")
print("\n".join(md))
