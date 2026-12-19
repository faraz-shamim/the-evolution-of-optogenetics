"""Revision analyses after Codex review round 1 (items P5I-01, -02, -03, -08, -09, -10, -13).
All analyses below were added AFTER the primary result was unmasked; they are labelled post hoc in the manuscript.
Run: python -I src/p5i_revision_r1.py   (needs P5I_RAW for the same-trial benchmark variant)"""
import os, sys, json, time
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *

ROOT = os.path.join(HERE, "..")
OUT = os.path.join(ROOT, "results", "revision_r1"); os.makedirs(OUT, exist_ok=True)
EP = os.path.join(ROOT, "results", "endpoint")
T = load_status().sort_values(["session", "pos"]).reset_index(drop=True)
coh = T.session.unique().tolist()
res = {}

def tci(v):
    v = np.asarray(v, float); n = len(v); m = v.mean(); se = v.std(ddof=1) / np.sqrt(n); t = stats.t.ppf(0.975, n - 1)
    return dict(n=int(n), mean=float(m), lo=float(m - t * se), hi=float(m + t * se), se=float(se))

# ---------------------------------------------------------------- 1. successor flow BEFORE conditioning on the target (P5I-01, P5I-13)
# eligible predecessor pair: t-2 = N performed active, t-1 in {L,N} performed active, consecutive ids, start-to-start <= 30 s.
c1 = (T.id - T.id_m1 == 1) & (T.id_m1 - T.id_m2 == 1) & (T.d1 <= MAX_START_TO_START) & (T.d2 <= MAX_START_TO_START)
elig = c1 & (T.status_m2 == "N") & T.perf_m2.fillna(False).astype(bool) & T.act_m2.fillna(False).astype(bool) & T.status_m1.isin(["L", "N"]) & \
       T.perf_m1.fillna(False).astype(bool) & T.act_m1.fillna(False).astype(bool)
E = T[elig].copy(); E["pred"] = np.where(E.status_m1 == "L", "PL", "PN")
E["succ"] = np.where(E.status == "N", np.where(E.performed & E.active, "N_performed", "N_not_performed"), np.where(E.status == "L", "L", "O"))
flow = E.groupby(["pred", "succ"]).size().unstack(fill_value=0)
flow["total"] = flow.sum(axis=1)
flow.to_csv(os.path.join(OUT, "successor_flow.tsv"), sep="\t")
byan = E.groupby(["subject_id", "pred", "succ"]).size().unstack(fill_value=0).reset_index(); byan["total"] = byan.drop(columns=["subject_id", "pred"]).sum(axis=1)
byan.to_csv(os.path.join(OUT, "successor_flow_by_animal.tsv"), sep="\t", index=False)
res["successor_flow"] = {p: {k: int(v) for k, v in flow.loc[p].items()} for p in flow.index}
# light-after-light: rows whose t-1 is L (eligible) and whose own status is L; expected under independence uses the same risk set
fL = E[E.pred == "PL"]; fN = E[E.pred == "PN"]
res["successor_flow"]["share_L_after_N"] = float((fN.status == "L").mean()); res["successor_flow"]["share_L_after_L"] = float((fL.status == "L").mean())
res["successor_flow"]["share_O_after_N"] = float((fN.status == "O").mean()); res["successor_flow"]["share_O_after_L"] = float((fL.status == "O").mean())
res["successor_flow"]["share_N_after_N"] = float((fN.status == "N").mean()); res["successor_flow"]["share_N_after_L"] = float((fL.status == "N").mean())
res["successor_flow"]["share_Nperformed_after_N"] = float((fN.succ == "N_performed").mean()); res["successor_flow"]["share_Nperformed_after_L"] = float((fL.succ == "N_performed").mean())
res["successor_flow"]["n_risk_PL"] = int(len(fL)); res["successor_flow"]["n_risk_PN"] = int(len(fN))
# expected L successors after L under independence with the PN-successor light share, same risk set
shareL_PN = float((fN.status == "L").mean())
res["successor_flow"]["expected_L_after_L_same_risk_set"] = float(shareL_PN * len(fL)); res["successor_flow"]["observed_L_after_L_same_risk_set"] = int((fL.status == "L").sum())
print("FLOW", flow.to_string())

# ---------------------------------------------------------------- 2. history through t-3, t-4 for the valid triples (P5I-01)
P = pd.read_csv(os.path.join(ROOT, "results", "pairs", "pairs.tsv"), sep="\t")
Tk = T.set_index(["session", "pos"])
def back(row, k):
    key = (row.session, row.pos - k)
    if key not in Tk.index: return ("missing", "missing")
    r = Tk.loc[key]
    gap = (row.id - r["id"]) != k
    st = r["status"]
    perf = bool(r["performed"]) and bool(r["active"])
    return (("gap_" if gap else "") + st, "performed" if perf else "not_performed")
rows = []
for r in P.itertuples():
    s3, p3 = back(r, 3); s4, p4 = back(r, 4)
    rows.append(dict(session=r.session, subject_id=r.subject_id, pos=r.pos, hist_class=r.hist_class, st_m3=s3, perf_m3=p3, st_m4=s4, perf_m4=p4))
H = pd.DataFrame(rows)
H.to_csv(os.path.join(OUT, "history_t3_t4_by_triple.tsv.gz"), sep="\t", index=False)
tab3 = H.groupby(["hist_class", "st_m3"]).size().unstack(fill_value=0); tab3.to_csv(os.path.join(OUT, "history_t3_table.tsv"), sep="\t")
tab4 = H.groupby(["hist_class", "st_m4"]).size().unstack(fill_value=0); tab4.to_csv(os.path.join(OUT, "history_t4_table.tsv"), sep="\t")
res["hist_t3"] = {c: {k: int(v) for k, v in tab3.loc[c].items()} for c in tab3.index}
res["hist_t4"] = {c: {k: int(v) for k, v in tab4.loc[c].items()} for c in tab4.index}
print("T-3", tab3.to_string()); print("T-4", tab4.to_string())

# ---------------------------------------------------------------- 3. E1 restricted so that t-3 is N (and, variant, t-3 and t-4 both N)  [post hoc]
S = pd.read_csv(os.path.join(EP, "scores_primary.tsv.gz"), sep="\t")
S = S.merge(H[["session", "pos", "st_m3", "perf_m3", "st_m4", "perf_m4"]], on=["session", "pos"], how="left")
def e1(Sx, label):
    St, A = animal_table(Sx, "s_scaled")
    cs = cohort_summary(A.delta.values)
    cs.update(label=label, n_animals=int(len(A)), n_sessions=int(len(St)), n_pairs_PL=int(A.n_PL.sum()), n_pairs_PN=int(A.n_PN.sum()),
              D_PN_mean=float(A.D_PN.mean()), D_PL_mean=float(A.D_PL.mean()), each={a: float(d) for a, d in zip(A.subject_id, A.delta)})
    return cs
variants = {"all_valid_triples": S,
            "t-3 status N (any outcome)": S[S.st_m3 == "N"],
            "t-3 N and performed": S[(S.st_m3 == "N") & (S.perf_m3 == "performed")],
            "t-3 and t-4 both N": S[(S.st_m3 == "N") & (S.st_m4 == "N")],
            "t-3 and t-4 both N and performed": S[(S.st_m3 == "N") & (S.st_m4 == "N") & (S.perf_m3 == "performed") & (S.perf_m4 == "performed")]}
# lag-stratified reference class: all PL targets vs PN targets whose most recent primary light was at t-3, at t-4, or earlier/none within 4 trials
isPL = S.hist_class == "PL"
variants["PN with primary light at t-3"] = S[isPL | ((S.hist_class == "PN") & (S.st_m3 == "L"))]
variants["PN with t-3 N and primary light at t-4"] = S[isPL | ((S.hist_class == "PN") & (S.st_m3 == "N") & (S.st_m4 == "L"))]
variants["PN with no primary light at t-3 or t-4"] = S[isPL | ((S.hist_class == "PN") & (S.st_m3.isin(["N", "O"])) & (S.st_m4.isin(["N", "O"])))]
SAFE = {"all_valid_triples": "all", "t-3 status N (any outcome)": "t3n", "t-3 N and performed": "t3nperf", "t-3 and t-4 both N": "t34n", "t-3 and t-4 both N and performed": "t34nperf",
        "PN with primary light at t-3": "pn_t3l", "PN with t-3 N and primary light at t-4": "pn_t4l", "PN with no primary light at t-3 or t-4": "pn_none"}
res["E1_t3_matched"] = {SAFE[k]: e1(v, k) for k, v in variants.items()}
pd.DataFrame([{k: v for k, v in d.items() if k != "each"} for d in res["E1_t3_matched"].values()]).to_csv(os.path.join(OUT, "E1_t3_matched.tsv"), sep="\t", index=False)
for k, d in res["E1_t3_matched"].items(): print("E1", d["label"], {a: round(d[a], 3) for a in ("mean", "ci95_lo", "ci95_hi", "p_signflip")}, d["n_animals"], d["n_sessions"], d["n_pairs_PL"], d["n_pairs_PN"])

# ---------------------------------------------------------------- 4. PN-only readout (G5 specified on the reference class)  (P5I-02)
def auc(y, s):
    r = stats.rankdata(s); n1 = (y == 1).sum(); n0 = (y == 0).sum()
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
rows = []
for a, g in S.groupby("subject_id"):
    for cl in ("PN", "PL", "all"):
        h = g if cl == "all" else g[g.hist_class == cl]
        y = (h.instr == "R").values.astype(int)
        if y.sum() < 5 or (1 - y).sum() < 5: continue
        rows.append(dict(subject_id=a, cls=cl, n=len(h), auc=auc(y, h.s_scaled.values),
                         sep=float(h[h.instr == "R"].s_scaled.mean() - h[h.instr == "L"].s_scaled.mean())))
AU = pd.DataFrame(rows); AU.to_csv(os.path.join(OUT, "readout_by_class_animals.tsv"), sep="\t", index=False)
res["readout"] = {}
for cl in ("PN", "PL", "all"):
    d = AU[AU.cls == cl]
    res["readout"][cl] = dict(auc_mean=float(d.auc.mean()), auc_min=float(d.auc.min()), auc_max=float(d.auc.max()), n_ge_055=int((d.auc >= 0.55).sum()), n=int(len(d)),
                              sep_mean=float(d.sep.mean()), targets=int(d.n.sum()))
print("READOUT", json.dumps(res["readout"], indent=0))

# ---------------------------------------------------------------- 5. next-trial behaviour: instruction-specific and all-performed  (P5I-08, P5I-09)
rows = []
for (a, cl, ins), g in P.groupby(["subject_id", "hist_class", "instr"]):
    c = int((g.response == "correct").sum()); i = int((g.response == "incorrect").sum()); e = int((g.response == "early lick").sum()); nr = int((g.response == "no response").sum())
    rows.append(dict(subject_id=a, cls=cl, instr=ins, n=len(g), correct=c, incorrect=i, early=e, noresp=nr, perf_resp=c / max(c + i, 1), correct_all=c / len(g), early_share=e / len(g)))
B = pd.DataFrame(rows); B.to_csv(os.path.join(OUT, "next_trial_behaviour_cells.tsv"), sep="\t", index=False)
res["behaviour"] = {}
for m in ("perf_resp", "correct_all", "early_share"):
    w = B.pivot_table(index=["subject_id", "instr"], columns="cls", values=m).reset_index(); w["diff"] = w.PL - w.PN
    for ins in ("R", "L"):
        d = w[w.instr == ins]; res["behaviour"][f"{m}_{ins}"] = dict(PL=float(d.PL.mean()), PN=float(d.PN.mean()), diff=tci(d["diff"].values), n_animals=int(len(d)))
    pa = w.groupby("subject_id")["diff"].mean(); res["behaviour"][f"{m}_avg"] = dict(PL=float(w.groupby("subject_id").PL.mean().mean()), PN=float(w.groupby("subject_id").PN.mean().mean()), diff=tci(pa.values))
# early-lick / no-response denominators on all valid targets and on scored targets
den = P.groupby("hist_class").response.value_counts().unstack(fill_value=0); den["total"] = den.sum(axis=1); den.to_csv(os.path.join(OUT, "target_response_counts_valid_triples.tsv"), sep="\t")
res["target_responses_valid"] = {c: {k.replace(" ", "_"): int(v) for k, v in den.loc[c].items()} for c in den.index}
Sr = S.merge(P[["session", "pos", "response"]], on=["session", "pos"], how="left")
den2 = Sr.groupby("hist_class").response.value_counts().unstack(fill_value=0); den2["total"] = den2.sum(axis=1); den2.to_csv(os.path.join(OUT, "target_response_counts_scored.tsv"), sep="\t")
res["target_responses_scored"] = {c: {k.replace(" ", "_"): int(v) for k, v in den2.loc[c].items()} for c in den2.index}
print("RESP scored", den2.to_string())
for k in ("perf_resp_R", "perf_resp_L", "perf_resp_avg", "correct_all_R", "correct_all_L", "correct_all_avg"):
    d = res["behaviour"][k]; print("BEH", k, round(d["PL"], 3), round(d["PN"], 3), {a: round(d["diff"][a], 3) for a in ("mean", "lo", "hi")})

# ---------------------------------------------------------------- 6. fold support: primary vs S13 (P5I-03)
def fold_support(Sx):
    g = Sx.groupby(["session", "block"]).agg(n=("pos", "size"), n_PL=("hist_class", lambda x: int((x == "PL").sum())), n_PN=("hist_class", lambda x: int((x == "PN").sum()))).reset_index()
    return g
F = fold_support(S); F.to_csv(os.path.join(OUT, "fold_composition_primary.tsv"), sep="\t", index=False)
# S13 requires every class x instruction cell >= MIN_CELL inside a block
def s13_support(Sx):
    ok = 0; sess = set()
    for (s, b), g in Sx.groupby(["session", "block"]):
        if session_contrast(g, "s_scaled") is not None: ok += 1; sess.add(s)
    return ok, len(sess)
ok, ns = s13_support(S)
res["fold_support"] = dict(primary_folds_with_targets=int(len(F)), primary_sessions=int(S.session.nunique()), s13_supported_folds=int(ok), s13_sessions=int(ns),
                           folds_median_targets=float(F.n.median()), folds_min_targets=int(F.n.min()), folds_max_targets=int(F.n.max()))
# primary contrast restricted to the sessions that contribute to S13 (isolates the support change)
sess13 = set()
for (s, b), g in S.groupby(["session", "block"]):
    if session_contrast(g, "s_scaled") is not None: sess13.add(s)
res["E1_in_S13_sessions"] = e1(S[S.session.isin(sess13)], "primary restricted to sessions contributing to S13")
d = res["E1_in_S13_sessions"]; print("FOLD", res["fold_support"]); print("E1 in S13 sessions", {a: round(d[a], 3) for a in ("mean", "ci95_lo", "ci95_hi")}, d["n_sessions"])

# ---------------------------------------------------------------- 7. same-trial benchmark, outcome-restricted variants (P5I-10)
import p5i_io as io
def same_trial_outcome(win, outcomes):
    rows = []
    for s in coh:
        t, u, spikes = load_session(s)
        okresp = t.response.isin(outcomes).values
        isL = ((t.status == "L") & t.performed & t.active).values & okresp
        isN = ((t.status == "N") & t.performed & t.active).values & okresp
        X = counts(spikes, t.pole_out_time.values, win[0], win[1]) / (win[1] - win[0])
        for j in range(len(spikes)):
            if u.cell_type.values[j] != "Wide width spiking": continue
            xl, xn = X[isL, j], X[isN, j]
            xl, xn = xl[np.isfinite(xl)], xn[np.isfinite(xn)]
            if len(xl) < 5 or len(xn) < 5: continue
            p = stats.ttest_ind(xl, xn, equal_var=False).pvalue if (xl.std() > 0 or xn.std() > 0) else 1.0
            rows.append(dict(session=s, subject_id=t.subject_id.iloc[0], unit=int(u.id.values[j]), rate_L=xl.mean(), rate_N=xn.mean(), nL=len(xl), nN=len(xn), p=p))
    return pd.DataFrame(rows)
def bsum(U):
    lower = U.rate_L < U.rate_N
    A = U.groupby("subject_id").apply(lambda g: g.rate_L.mean() / g.rate_N.mean(), include_groups=False)
    return dict(units=int(len(U)), animals=int(U.subject_id.nunique()), ratio_of_means=float(U.rate_L.mean() / U.rate_N.mean()), n_lower=int(lower.sum()), frac_lower=float(lower.mean()),
                n_sig_lower=int(((U.p < 0.05) & lower).sum()), n_sig_higher=int(((U.p < 0.05) & ~lower).sum()), animal_ratio=tci(A.values), animal_ratio_each={k: float(v) for k, v in A.items()})
res["benchmark_outcome"] = {}
for nm, oc in (("correct_and_incorrect", ["correct", "incorrect"]), ("correct_only", ["correct"])):
    U = same_trial_outcome(W_SAME_TRIAL, oc); U.to_csv(os.path.join(OUT, f"same_trial_units_{nm}.tsv"), sep="\t", index=False)
    res["benchmark_outcome"][nm] = bsum(U)
    d = res["benchmark_outcome"][nm]; print("BENCH", nm, d["units"], round(d["ratio_of_means"], 3), d["n_lower"], d["n_sig_lower"], d["n_sig_higher"], {a: round(d["animal_ratio"][a], 3) for a in ("mean", "lo", "hi")})
# anatomical context: unit coordinates are in the NWB units table; summarised elsewhere (derived_numbers). Not re-derived here.


# ---------------------------------------------------------------- 8. spacing of light trials and E1-session denominators (P5I-01, P5I-09, P5I-13)
gaps = []
for s_, g in T[T.performed & T.active].groupby("session"):
    g = g.sort_values("pos"); ids = g.id.values; st = g.status.values
    li = np.where(np.isin(st, ["L", "O"]))[0]
    for a_, b_ in zip(li[:-1], li[1:]):
        if (ids[b_] - ids[a_]) == (b_ - a_):          # contiguous run of performed active rows between the two light trials
            gaps.append(dict(session=s_, gap=int(ids[b_] - ids[a_])))
G = pd.DataFrame(gaps); gd = G.gap.value_counts().sort_index()
res["light_spacing"] = dict(n_pairs=int(len(G)), min_gap=int(G.gap.min()), counts={f"g{int(k)}": int(v) for k, v in gd.items()}, max_gap=int(G.gap.max()), share_gap_ge_3=float((G.gap >= 3).mean()))
print("SPACING", res["light_spacing"])
St1 = pd.read_csv(os.path.join(EP, "primary_E1_scaled_SD_sessions.tsv"), sep="\t")
S37 = S[S.session.isin(St1.session)]
Sr37 = S37.merge(P[["session", "pos", "response"]], on=["session", "pos"], how="left")
d37 = Sr37.groupby("hist_class").response.value_counts().unstack(fill_value=0); d37["total"] = d37.sum(axis=1)
d37.to_csv(os.path.join(OUT, "target_response_counts_E1_sessions.tsv"), sep="\t")
res["target_responses_E1"] = {c: {k.replace(" ", "_"): int(v) for k, v in d37.loc[c].items()} for c in d37.index}
print("E1 sessions responses", d37.to_string())

json.dump(res, open(os.path.join(OUT, "revision_r1_summary.json"), "w"), indent=1, default=str)
print("done")
