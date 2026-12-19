"""LaTeX tables of the manuscript, written from saved outputs only. python -I final/final_tables.py"""
import os, json, sys
sys.stdout.reconfigure(encoding="utf-8")
import pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, ".."))
R = lambda p: os.path.join(P, "results", p); M = lambda p: os.path.join(P, "final", "tables", p); INV = lambda p: os.path.join(P, "investigation", "results", p)
os.makedirs(os.path.join(P, "final", "tables"), exist_ok=True)
lab = json.load(open(R("animal_labels.json")))
def f(x, d=2):
    if x is None or x != x: return "\u2014"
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
Animal & Sessions & Scored targets PL/PN & Readout AUC & Separation after no-light & Contrast $\Delta$ (training SD) & Rate diff.\ (spikes/s) & Perf.\ diff.\\
\midrule
"""
open(M("table_animals.tex"), "w", encoding="utf-8").write(hdr + "\n".join(rows) + "\n\\midrule\n" + tot + "\n\\bottomrule\n\\end{tabular}\n")
# supplement: sensitivity
S = pd.read_csv(R("endpoint/sensitivity_set.tsv"), sep="\t")
NM = {"primary": "Primary (window 0.65--1.25 s)", "S1": "1. window 0.30--1.25 s", "S2": "2. window 0--0.6 s", "S3": "3. window 0--1.25 s", "S4": "4. wide units, no rate floor", "S5": "5. all spike-width classes, rate $\\geq$1", "S6": "6. axis trained on all no-light trials",
      "S7": "7. axis trained on correct reference trials", "S8": "8. correct targets only", "S9": "9. targets without early lick", "S10": "10. one-back history", "S11": "11. 10 temporal blocks", "S12": "12. unshrunk axis", "S13": "13. block-stratified",
      "S14": "14. position-adjusted", "S15": "15. sessions with $\\geq$6 units", "S16": "16. equal session weights within animal"}
S["k"] = S.label.str.split("_").str[0]; S["o"] = S.k.map(lambda k: 0 if k == "primary" else int(k[1:])); S = S.sort_values("o")
S13_SESS = int(json.load(open(R("respecified/respecified_summary.json")))["same_rows_S13"]["sessions"])   # saved output: sessions with scored same-row folds
# S16 (equal session weights within animal): session count and separation are taken from the saved session table of the primary analysis after checking that it reproduces the saved cohort mean
ss = pd.read_csv(R("endpoint/primary_E1_scaled_SD_sessions.tsv"), sep="\t")
s16 = S[S.k == "S16"].iloc[0]; _an = ss.groupby("subject_id").agg(delta=("delta", "mean"), d_pn=("D_PN", "mean"))
assert abs(_an.delta.mean() - s16["mean"]) < 1e-9, "S16 not reproduced from the session table"
S16_SESS, S16_SEP = len(ss), float(_an.d_pn.mean())
def _sess(r):
    if not pd.isna(r.n_sessions): return str(int(r.n_sessions))
    return str(S13_SESS) if r.k == "S13" else (str(S16_SESS) if r.k == "S16" else "\u2014")
def _sep(r):
    if r.k == "S16": return f(S16_SEP)
    return f(r.D_PN_mean)
rows = [" & ".join([NM[r.k], str(int(r.n_animals)), _sess(r), f(r["mean"], 3), ci(r.ci95_lo, r.ci95_hi, 3), f(r.p_signflip), _sep(r)]) + r" \\" for _, r in S.iterrows()]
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
rows = [" & ".join([r"\raggedright " + nm, f"{sf[c]['total']:,}", f"{sf[c]['N_performed']:,}", f"{sf[c]['N_not_performed']:,}", f"{sf[c]['L']:,}", f"{sf[c]['O']:,}"]) + r" \\" for c, nm in (("PL", r"Previous light ($t-1$), no light at $t-2$"), ("PN", r"No light at $t-1$ and $t-2$"))]
def _h(*lines): return r"\begin{tabular}[b]{@{}c@{}}" + r"\\".join(lines) + r"\end{tabular}"
open(M("table_flow.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{p{3.6cm}rrrrr}
\toprule
Eligible predecessor pair & Pairs & """ + _h("Next: no light,", "performed") + " & " + _h("Next: no light,", "not performed") + " & " + _h("Next:", "analysed light") + " & " + _h("Next: other", "flagged", "configuration") + r"""\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
rows = []
for c, nm in (("PL", "PL"), ("PN", "PN")):
    rows.append(" & ".join([r"\ensuremath{\mathrm{" + nm + "}}", f"{sum(h3[c].values()):,}", f"{h3[c]['L']:,}", f"{h3[c]['N']:,}", f"{h3[c]['O']:,}", f"{h4[c]['L']:,}", f"{h4[c]['N']:,}", f"{h4[c]['O']:,}"]) + r" \\")
open(M("table_history.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lrrrrrrr}
\toprule
 & Triples & \multicolumn{3}{c}{Trial $t-3$} & \multicolumn{3}{c}{Trial $t-4$}\\
\cmidrule(lr){3-5}\cmidrule(lr){6-8}
Class & & Analysed light & No light & Other flagged & Analysed light & No light & Other flagged\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
NMV = {"all": "All valid triples (primary)", "t3n": "No light at $t-3$ (PN restricted; PL unaffected)", "t3nperf": "Performed no-light at $t-3$ (both classes)", "t34n": "No light at $t-3$ and $t-4$ (both classes)", "t34nperf": "Performed no-light at $t-3$ and $t-4$ (both classes)",
       "pn_t3l": "PN only: analysed light at $t-3$", "pn_t4l": "PN only: no light at $t-3$, analysed light at $t-4$", "pn_none": "PN only: no analysed light at $t-3$ or $t-4$"}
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
NMR = {"frozen": "Prespecified analysis (primary)", "cover": "Windows beyond the 5.25 s observation horizon treated as missing", "train_screen": "Rate floor applied within the training partition", "cover_train_screen": "Both changes (observed-window analysis)", "cover_min_train_screen": "Both changes, stricter horizon (4.98 s)"}
rows = []
def two(a, b): return r"\begin{tabular}[c]{@{}c@{}}" + a + r"\\" + "{" + b + "}" + r"\end{tabular}"
def hdr(*lines): return r"\begin{tabular}[b]{@{}c@{}}" + r"\\".join(lines) + r"\end{tabular}"
for k, nm in NMR.items():
    r = V.loc[k]
    rows.append(" & ".join([r"\raggedright " + nm, f"{int(r.targets_scored):,}", f"{int(r.n_PL):,}/{int(r.n_PN):,}", two(f(r.E1_mean, 3), ci(r.E1_ci95_lo, r.E1_ci95_hi, 3)), f"{f(r.PN_auc_mean)} ({int(r.PN_animals_ge055)}/{int(r.PN_animals)})", f(r.D_PN_mean), two(f(r.NC_mean, 3), ci(r.NC_lo, r.NC_hi, 3)), two(f(r.E3_mean, 3), ci(r.E3_lo, r.E3_hi, 3))]) + r" \\")
open(M("table_respecified.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{p{2.9cm}rrcccc c}
\toprule
Specification & """ + hdr("Scored", "targets") + " & " + hdr("Targets", "PL/PN") + " & " + hdr("Cohort mean", "(95\\% interval)") + " & " + hdr("AUC after", "no-light", "(animals", r"$\geq$0.55)") + " & " + hdr("Separation", "after", "no-light") + " & " + hdr("Negative", "control", "(95\\% interval)") + " & " + hdr("Offset", "(95\\% interval)") + r"""\\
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
 & Contrast & \multicolumn{3}{c}{All 38 scored sessions, block length} & 37 sessions fixed & Observed-window analysis\\
\cmidrule(lr){3-5}
Animal & (primary) & 5 & 10 & 20 & 10 & 10\\
\midrule
""" + "\n".join(rows[:-1]) + "\n\\midrule\n" + rows[-1] + "\n\\bottomrule\n\\end{tabular}\n")
# ============ exploratory investigation tables (investigation/results/summary)
C = pd.read_csv(INV("summary/decoder_cohort.tsv"), sep="\t")
def cell(cohort, d, w):
    r = C[(C.cohort == cohort) & (C.evalset == "PN") & (C.support == "common") & (C.decoder == d) & (C.window == w)].iloc[0]
    return f"{f(r['mean'], 3)} {ci(r.lo, r.hi, 3)} ({int(r.n_ge055)}/{int(r.n)})"
DN = {"D0": "Projection (D0)", "D1": "Logistic regression (D1)", "D2": "Shrinkage LDA (D2)"}
rows = [" & ".join([DN[d]] + [cell(c, d, w) for c, w in (("thal", "W1"), ("thal", "DLY_ALL"), ("alm", "W1"), ("alm", "DLY_ALL"))]) + r" \\" for d in ("D0", "D1", "D2")]
open(M("table_decoders.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{p{3.0cm}cccc}
\toprule
 & \multicolumn{2}{c}{Thalamus} & \multicolumn{2}{c}{Left ALM}\\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Decoder & W1 & Delay 0--1.2 s & W1 & Delay 0--1.2 s\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
WN = {"SMP1": "Sample 0--0.4 s", "SMP2": "Sample 0.4--0.8 s", "SMP3": "Sample 0.8--1.2 s", "SMP_ALL": "Sample 0--1.2 s", "DLY1": "Delay 0--0.4 s", "DLY2": "Delay 0.4--0.8 s", "DLY3": "Delay 0.8--1.2 s", "DLY_ALL": "Delay 0--1.2 s", "W1": "W1 (delay 0.65--1.25 s)"}
rows = []
for w in ["SMP1", "SMP2", "SMP3", "SMP_ALL", "DLY1", "DLY2", "DLY3", "DLY_ALL", "W1"]:
    cells = []
    for c in ("thal", "alm"):
        for d in ("D0", "D1", "D2"):
            r = C[(C.cohort == c) & (C.evalset == "PN") & (C.support == "common") & (C.decoder == d) & (C.window == w)].iloc[0]; cells.append(f"{f(r['mean'], 3)} ({int(r.n_ge055)})")
    rows.append(" & ".join([WN[w]] + cells) + r" \\")
open(M("table_windows.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lcccccc}
\toprule
 & \multicolumn{3}{c}{Thalamus} & \multicolumn{3}{c}{Left ALM}\\
\cmidrule(lr){2-4}\cmidrule(lr){5-7}
Window & D0 & D1 & D2 & D0 & D1 & D2\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
I = pd.read_csv(INV("injection/injection_summary.tsv"), sep="\t")
rows = [" & ".join([f(r.delta), f"{100 * r.rel_to_separation:.0f}", f(r.mean_estimate, 3), f"{100 * r.p_ci95_excludes_zero:.1f}", f"{100 * r.p_excludes_zero_in_loss_direction:.1f}", f"{100 * r.p_equivalence_90_in_pm010:.1f}"]) + r" \\" for _, r in I.iterrows()]
open(M("table_injection.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{rrrrrr}
\toprule
\begin{tabular}[b]{@{}c@{}}Injected\\loss\end{tabular} & \begin{tabular}[b]{@{}c@{}}Percent of\\separation\end{tabular} & \begin{tabular}[b]{@{}c@{}}Mean\\estimate\end{tabular} & \begin{tabular}[b]{@{}c@{}}95\% interval\\excludes 0 (\%)\end{tabular} & \begin{tabular}[b]{@{}c@{}}Excludes 0,\\loss direction (\%)\end{tabular} & \begin{tabular}[b]{@{}c@{}}90\% interval in\\$\pm$0.10 (\%)\end{tabular}\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
# population size (written once the size summaries exist)
sz = []
for c, cn in (("thal", "Thalamus"), ("alm", "Left ALM")):
    p = INV(f"summary/size_curve_{c}.tsv")
    if os.path.exists(p): sz.append((cn, pd.read_csv(p, sep="\t"), pd.read_csv(INV(f"summary/size_slope_{c}.tsv"), sep="\t")))
if sz:
    rows = []
    for cn, Z, SL in sz:
        for w, wn in (("W1", "W1"), ("SMP_ALL", "Sample 0--1.2 s"), ("DLY_ALL", "Delay 0--1.2 s")):
            for d in ("D0", "D1", "D2"):
                z = Z[(Z.window == w) & (Z.decoder == d)].set_index("level"); sl = SL[(SL.window == w) & (SL.decoder == d)]
                if not len(z) or not len(sl): continue
                sl = sl.iloc[0]; ns = int(z.n_sessions.iloc[0])
                rows.append(" & ".join([cn, wn, d, str(ns)] + [f(z.loc[k, "mean"], 3) for k in ("3", "5", "8", "full")] + [f"{f(sl['mean'], 3)} {ci(sl.lo, sl.hi, 3)}"]) + r" \\")
    open(M("table_size.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{lllrrrrrl}
\toprule
Cohort & Window & Decoder & Sessions & 3 units & 5 units & 8 units & All units & \begin{tabular}[b]{@{}c@{}}Slope per doubling\\(95\% interval)\end{tabular}\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
Q = {"ii": "Instruction-trained, instruction label", "ic": "Instruction-trained, choice label", "cc": "Choice-trained, choice label", "ci": "Choice-trained, instruction label", "instr_correct": "Instruction-trained: instruction label, correct targets", "instr_incorrect": "Instruction-trained: instruction label, incorrect targets"}
rows = []
for c, fn, cn in (("thal", "choice_cohort.tsv", "Thalamus"), ("alm", "choice_cohort_alm.tsv", "Left ALM")):
    CC = pd.read_csv(INV("summary/" + fn), sep="\t")
    for w, wn in (("W1", "W1"), ("DLY_ALL", "Delay 0--1.2 s")):
        for q, qn in Q.items():
            r = CC[(CC.decoder == "D0") & (CC.window == w) & (CC.quantity == q)].iloc[0]
            rows.append(" & ".join([cn, wn, qn, str(int(r.n)), f"{f(r['mean'], 3)} {ci(r.lo, r.hi, 3)}"]) + r" \\")
open(M("table_choice.tex"), "w", encoding="utf-8").write(r"""\begin{tabular}{llp{6.2cm}rl}
\toprule
Cohort & Window & Quantity (projection, D0) & Animals & AUC (95\% interval)\\
\midrule
""" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
print("tables ok")
