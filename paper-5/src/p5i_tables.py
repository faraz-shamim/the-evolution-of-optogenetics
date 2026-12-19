"""LaTeX tables from saved outputs. python -I src/p5i_tables.py"""
import os, json, sys
sys.stdout.reconfigure(encoding="utf-8")
import pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, ".."))
R = lambda p: os.path.join(P, "results", p); M = lambda p: os.path.join(P, "manuscript", p)
lab = json.load(open(R("animal_labels.json")))
def f(x, d=2):
    s = f"{x:.{d}f}"
    if float(s) == 0 and x != 0: s = f"{x:.{d + 1}f}"      # avoid printing a non-zero limit as 0.00 / -0.00
    return s.replace("-", "$-$") if s.startswith("-") else s
def ci(l, h, d=2): return f"[{f(l, d)}, {f(h, d)}]"
ea = pd.read_csv(R("endpoint/primary_E1_scaled_SD_animals.tsv"), sep="\t"); ab = pd.read_csv(R("endpoint/primary_animal_bootstrap.tsv"), sep="\t").set_index("subject_id")
ar = pd.read_csv(R("endpoint/stageA_animal_readout.tsv"), sep="\t").set_index("subject_id"); cs = json.load(open(R("pairs/checks_summary.json")))
rows = []
for _, r in ea.iterrows():
    a = r.subject_id
    rows.append(" & ".join([lab[a], str(int(r.sessions)), f"{int(r.n_PL):,}/{int(r.n_PN):,}", f(ar.loc[a, "auc"]), f(r.D_PN), f"{f(r.delta)} {ci(ab.loc[a,'boot_lo'], ab.loc[a,'boot_hi'])}", f(cs["E4"]["W1_late_delay_0.65-1.25"]["each"][a]), f(cs["E5"]["perf"]["each"][a], 3)]) + r" \\")
ps = json.load(open(R("endpoint/primary_summary.json")))["E1_scaled_SD"]
tot = " & ".join(["Cohort", str(int(ea.sessions.sum())), f"{int(ea.n_PL.sum()):,}/{int(ea.n_PN.sum()):,}", f(ar.auc.mean()), f(ps["D_PN_mean"]), f"{f(ps['mean'])} {ci(ps['ci95_lo'], ps['ci95_hi'])}", f(cs['E4']['W1_late_delay_0.65-1.25']['diff_spikes_per_s']['mean']), f(cs['E5']['perf']['diff']['mean'], 3)]) + r" \\"
hdr = r"""\begin{tabular}{lrrrrlrr}
\toprule
Animal & Sessions & Triples PL/PN & Readout AUC & Separation after no-light & Coding contrast $\Delta$ (training SD) & Rate diff.\ (spikes/s; frozen counter) & Perf.\ diff.\\
\midrule
"""
open(M("table_animals.tex"), "w", encoding="utf-8").write(hdr + "\n".join(rows) + "\n\\midrule\n" + tot + "\n\\bottomrule\n\\end{tabular}\n")
# supplement: sensitivity
S = pd.read_csv(R("endpoint/sensitivity_set.tsv"), sep="\t")
NM = {"primary": "Primary (window 0.65--1.25 s)", "S1": "S1 window 0.30--1.25 s", "S2": "S2 window 0--0.6 s", "S3": "S3 window 0--1.25 s", "S4": "S4 wide units, no rate floor", "S5": "S5 all spike-width classes, rate $\\geq$1", "S6": "S6 axis trained on all no-light trials",
      "S7": "S7 axis trained on correct reference trials", "S8": "S8 correct targets only", "S9": "S9 targets without early lick", "S10": "S10 one-back history", "S11": "S11 10 temporal blocks", "S12": "S12 unshrunk axis", "S13": "S13 block-stratified",
      "S14": "S14 position-adjusted", "S15": "S15 sessions with $\\geq$6 units", "S16": "S16 equal session weights within animal"}
S["k"] = S.label.str.split("_").str[0]; S["o"] = S.k.map(lambda k: 0 if k == "primary" else int(k[1:])); S = S.sort_values("o")
rows = [" & ".join([NM[r.k], str(int(r.n_animals)), "" if pd.isna(r.n_sessions) else str(int(r.n_sessions)), f(r["mean"], 3), ci(r.ci95_lo, r.ci95_hi, 3), f(r.p_signflip), f(r.D_PN_mean)]) + r" \\" for _, r in S.iterrows()]
open(M("table_sensitivity.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrrlrr}
\toprule
Analysis & Animals & Sessions & Cohort mean & 95\% interval & Sign-flip $p$ & Separation after no-light\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
# leave-one-animal-out
L = pd.read_csv(R("endpoint/primary_loao.tsv"), sep="\t")
rows = [" & ".join([lab[r.left_out], f(r["mean"], 3), ci(r.ci95_lo, r.ci95_hi, 3)]) + r" \\" for _, r in L.iterrows()]
open(M("table_loao.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrl}
\toprule
Animal left out & Cohort mean of remaining six & 95\% interval\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
# ---- review-round tables (post hoc): successor flow, history through lag 4, lag-matched contrasts
rv = json.load(open(R("revision_r1/revision_r1_summary.json")))
sf = rv["successor_flow"]; h3 = rv["hist_t3"]; h4 = rv["hist_t4"]
rows = [" & ".join([nm, f"{sf[c]['total']:,}", f"{sf[c]['N_performed']:,}", f"{sf[c]['N_not_performed']:,}", f"{sf[c]['L']:,}", f"{sf[c]['O']:,}"]) + r" \\" for c, nm in (("PL", r"Previous light (t$-$1), no light at t$-$2"), ("PN", r"No light at t$-$1 and t$-$2"))]
open(M("table_flow.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrrrr}
\toprule
Eligible predecessor pair & Pairs & Next: no light, performed & Next: no light, not performed & Next: primary light & Next: other light\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
rows = []
for c, nm in (("PL", "PL"), ("PN", "PN")):
    rows.append(" & ".join([r"\ensuremath{\mathrm{" + nm + "}}", f"{sum(h3[c].values()):,}", f"{h3[c]['L']:,}", f"{h3[c]['N']:,}", f"{h3[c]['O']:,}", f"{h4[c]['L']:,}", f"{h4[c]['N']:,}", f"{h4[c]['O']:,}"]) + r" \\")
open(M("table_history.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrrrrrr}
\toprule
 & Triples & \multicolumn{3}{c}{Trial t$-$3} & \multicolumn{3}{c}{Trial t$-$4}\\
\cmidrule(lr){3-5}\cmidrule(lr){6-8}
Class & & Primary light & No light & Other light & Primary light & No light & Other light\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
NMV = {"all": "All valid triples (primary)", "t3n": "No light at t$-$3 (PN restricted; PL unaffected)", "t3nperf": "Performed no-light at t$-$3 (both classes)", "t34n": "No light at t$-$3 and t$-$4 (both classes)", "t34nperf": "Performed no-light at t$-$3 and t$-$4 (both classes)",
       "pn_t3l": "PN only: primary light at t$-$3", "pn_t4l": "PN only: no light at t$-$3, primary light at t$-$4", "pn_none": "PN only: no primary light at t$-$3 or t$-$4"}
E = rv["E1_t3_matched"]; rows = []
for k, nm in NMV.items():
    d = E[k]; rows.append(" & ".join([nm, str(d["n_sessions"]), f"{d['n_pairs_PL']:,}/{d['n_pairs_PN']:,}", f(d["mean"], 3), ci(d["ci95_lo"], d["ci95_hi"], 3), f(d["p_signflip"])]) + r" \\")
open(M("table_lagmatched.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrlr}
\toprule
Restriction on the histories (class named in each row) & Sessions & Targets PL/PN & Cohort mean (95\% interval) & Sign-flip $p$\\
\midrule
""".replace("lrrlr", "lrrrll").replace("Cohort mean (95\\% interval) & Sign-flip $p$", "Cohort mean & 95\\% interval \\& Sign-flip $p$").replace("\\&", "&") + "\n".join(rows).replace(" & Sign", " & Sign") + "\n\\bottomrule\n\\end{tabular}\n")
# ---- review round 2 (post hoc): re-specified readout and bootstrap sensitivity
V = pd.read_csv(R("respecified/variant_summary.tsv"), sep="\t").set_index("variant")
NMR = {"frozen": "Frozen specification (primary)", "cover": "Windows beyond the 5.25 s empirical horizon treated as missing", "train_screen": "Rate floor applied within the training partition", "cover_train_screen": "Both changes (re-specified readout)", "cover_min_train_screen": "Both changes, stricter horizon (4.98 s)"}
rows = []
for k, nm in NMR.items():
    r = V.loc[k]
    rows.append(" & ".join([nm, f"{int(r.targets_scored):,}", f"{int(r.n_PL):,}/{int(r.n_PN):,}", f(r.E1_mean, 3), ci(r.E1_ci95_lo, r.E1_ci95_hi, 3), f"{f(r.PN_auc_mean)} ({int(r.PN_animals_ge055)}/{int(r.PN_animals)})", f(r.D_PN_mean), f"{f(r.NC_mean, 3)} {ci(r.NC_lo, r.NC_hi, 3)}", f"{f(r.E3_mean, 3)} {ci(r.E3_lo, r.E3_hi, 3)}"]) + r" \\")
open(M("table_respecified.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrrlcclc}
\toprule
Specification & Scored targets & Targets PL/PN & Cohort mean & 95\% interval & Reference-class AUC (animals $\geq$0.55) & Separation after no-light & Negative control (95\% interval) & Offset E3 (95\% interval)\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
BT = pd.read_csv(R("respecified/bootstrap_sensitivity.tsv"), sep="\t")
def bi(label, blk, a):
    g = BT[(BT.label == label) & (BT.block == blk) & (BT.subject_id == a)].iloc[0]; return ci(g.boot_lo, g.boot_hi, 2)
rows = []
for a in ea.subject_id:
    d = ea[ea.subject_id == a].delta.iloc[0]
    rows.append(" & ".join([lab[a], f(d, 2), bi("frozen_all38", 5, a), bi("frozen_all38", 10, a), bi("frozen_all38", 20, a), bi("frozen_e1_sessions", 10, a), bi("respecified_all", 10, a)]) + r" \\")
def ivr(label, blk): g = BT[(BT.label == label) & (BT.block == blk)].iloc[0]; return f"{f(g.iv_mean, 3)} ({f(g.iv_se, 3)})"
rows.append(" & ".join(["Inverse-variance mean (SE)", "", ivr("frozen_all38", 5), ivr("frozen_all38", 10), ivr("frozen_all38", 20), ivr("frozen_e1_sessions", 10), ivr("respecified_all", 10)]) + r" \\")
open(M("table_bootsens.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrllllll}
\toprule
 & Contrast & \multicolumn{3}{c}{All 38 scored sessions, block length} & 37 sessions fixed & Re-specified readout\\
\cmidrule(lr){3-5}
Animal & (frozen) & 5 & 10 & 20 & 10 & 10\\
\midrule
""" + "\n".join(rows[:-1]) + "\n\\midrule\n" + rows[-1] + "\n\\bottomrule\n\\end{tabular}\n")
print("tables ok")
