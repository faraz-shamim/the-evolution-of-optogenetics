"""Instruction versus choice (plan section 5). Reads pred_<cohort>_choice_{instr,choice}_<window>. Usage: python -I src/inv_choice.py [thal|alm]"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic, inv_summarise as sm
SUM = sm.SUM
COH = sys.argv[1] if len(sys.argv) > 1 else "thal"
SFX = "" if COH == "thal" else "_alm"
rows, arows = [], []
for w in ic.WINDOW_ORDER:
    Pi, Pc = sm.load(COH, "choice_instr", w), sm.load(COH, "choice_choice", w)
    if Pi is None or Pc is None: continue
    Pi, Pc = Pi[Pi.hist_class == "PN"], Pc[Pc.hist_class == "PN"]
    # common targets across the two training labels and the three decoders
    ki = set(map(tuple, sm.common(Pi)[["session", "pos"]].values)); kc = set(map(tuple, sm.common(Pc)[["session", "pos"]].values)); keep = ki & kc
    f = lambda P: P[[(s, p) in keep for s, p in zip(P.session, P.pos)]]
    Pi, Pc = f(Pi), f(Pc)
    for d in ic.DECODERS:
        a, b = Pi[Pi.decoder == d], Pc[Pc.decoder == d]
        per, ntg = {}, {}
        for name, P, lab in (("ii", a, "instr"), ("ic", a, "choice"), ("cc", b, "choice"), ("ci", b, "instr")):
            # animal AUC = target-count-weighted mean of the session AUCs (sessions with at least five targets per class); ntg = targets of those sessions
            A, _ = sm.animal_auc(P, lab); per[name] = A.set_index("subject_id"); ntg[name] = int(A.n_targets.sum())
        # pooled animal AUC for the instruction label on correct and on incorrect targets (incorrect: instruction = opposite of choice)
        for tr, P in (("instr", a), ("choice", b)):
            for sub, mask in (("correct", P.response == "correct"), ("incorrect", P.response == "incorrect")):
                Q = P[mask]; v = {}; nt = 0
                for s_, g in Q.groupby("subject_id"):
                    if (g.instr == "R").sum() >= 5 and (g.instr == "L").sum() >= 5: v[s_] = ic.auc((g.instr == "R").astype(int), g.score); nt += len(g)
                per[f"{tr}_{sub}"] = pd.DataFrame({"auc": pd.Series(v)}); ntg[f"{tr}_{sub}"] = int(nt)   # scores pooled over the sessions of an animal; nt = targets of contributing animals
        for name, A in per.items():
            st = ic.cohort_stats(A.auc.values, 0.5); st.update(window=w, decoder=d, quantity=name, n_targets=ntg[name])
            st["cohort"] = COH; rows.append(st)
            for s_, r_ in A.iterrows(): arows.append(dict(cohort=COH, window=w, decoder=d, quantity=name, subject_id=s_, auc=r_.auc))
        # paired contrasts
        for nm, x, y in (("choice_label_minus_instr_label__instr_trained", "ic", "ii"), ("choice_label_minus_instr_label__choice_trained", "cc", "ci"), ("choice_trained_choice_minus_instr_trained_instr", "cc", "ii")):
            dlt = per[x].auc.sub(per[y].auc).dropna(); st = ic.cohort_stats(dlt.values, 0.0); st.update(window=w, decoder=d, quantity=nm, cohort=COH); rows.append(st)
R = pd.DataFrame(rows); R.to_csv(os.path.join(SUM, f"choice_cohort{SFX}.tsv"), sep="\t", index=False)
pd.DataFrame(arows).to_csv(os.path.join(SUM, f"choice_animals{SFX}.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
print(R[R.decoder == "D0"][["window", "quantity", "n", "mean", "lo", "hi"]].round(3).to_string())

# pre-specified readings (plan section 5): choice-dominated if choice-label AUC exceeds instruction-label AUC by >= 0.03 with paired CI excluding 0
import json
rd = {}
for tr, nm in (("instr_trained", "choice_label_minus_instr_label__instr_trained"), ("choice_trained", "choice_label_minus_instr_label__choice_trained")):
    x = R[R.quantity == nm]
    for d in ic.DECODERS:
        for w in ic.WINDOW_ORDER:
            r = x[(x.decoder == d) & (x.window == w)]
            if not len(r): continue
            r = r.iloc[0]
            reading = "choice-dominated" if (r["mean"] >= 0.03 and r["lo"] > 0) else ("instruction-dominated" if (r["mean"] <= -0.03 and r["hi"] < 0) else "not distinguished")
            rd[f"{tr}|{d}|{w}"] = dict(mean=float(r["mean"]), lo=float(r["lo"]), hi=float(r["hi"]), reading=reading)
json.dump(rd, open(os.path.join(SUM, f"choice_readings{SFX}.json"), "w"), indent=1)
from collections import Counter
print(COH, Counter(v["reading"] for v in rd.values()))
print([k for k, v in rd.items() if v["reading"] != "not distinguished"])
