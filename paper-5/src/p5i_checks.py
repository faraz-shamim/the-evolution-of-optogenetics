"""Benchmarks (same-trial), next-trial rate/behaviour checks (E4, E5), selection and balance diagnostics. Protocol v1 sections 7 and 4.
Run: python -I src/p5i_checks.py"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *

BM = os.path.join(HERE, "..", "results", "benchmark"); os.makedirs(BM, exist_ok=True)
PR = os.path.join(HERE, "..", "results", "pairs")
coh = load_status().session.unique().tolist()
rng = np.random.default_rng(SEED + 2)

def tci(v, level=0.95):
    v = np.asarray(v, float); n = len(v); m = v.mean(); se = v.std(ddof=1) / np.sqrt(n); tq = stats.t.ppf(0.5 + level / 2, n - 1)
    return dict(n=n, mean=float(m), se=float(se), lo=float(m - tq * se), hi=float(m + tq * se), min=float(v.min()), max=float(v.max()))

# ------------------------------------------------------------------ 7.1 same-trial benchmark
def same_trial(win):
    rows = []
    for s in coh:
        t, u, spikes = load_session(s)
        isL = ((t.status == "L") & t.performed & t.active).values
        isN = ((t.status == "N") & t.performed & t.active).values
        X = counts(spikes, t.pole_out_time.values, win[0], win[1]) / (win[1] - win[0])
        for j in range(len(spikes)):
            if u.cell_type.values[j] != "Wide width spiking": continue
            xl, xn = X[isL, j], X[isN, j]
            xl, xn = xl[np.isfinite(xl)], xn[np.isfinite(xn)]
            if len(xl) < 5 or len(xn) < 5: continue
            p = stats.ttest_ind(xl, xn, equal_var=False).pvalue if (xl.std() > 0 or xn.std() > 0) else 1.0
            rows.append(dict(session=s, subject_id=t.subject_id.iloc[0], unit=int(u.id.values[j]), rate_L=xl.mean(), rate_N=xn.mean(), nL=len(xl), nN=len(xn), p=p))
    return pd.DataFrame(rows)

def bench_summary(U, label):
    lower = U.rate_L < U.rate_N
    out = dict(label=label, units=int(len(U)), animals=int(U.subject_id.nunique()),
               ratio_of_means=float(U.rate_L.mean() / U.rate_N.mean()),
               median_unit_ratio=float(np.median((U.rate_L / U.rate_N)[U.rate_N > 0])),
               mean_unit_ratio=float((U.rate_L / U.rate_N)[U.rate_N > 0].mean()),
               frac_lower=float(lower.mean()), n_lower=int(lower.sum()),
               n_sig_lower=int(((U.p < 0.05) & lower).sum()), n_sig_higher=int(((U.p < 0.05) & ~lower).sum()),
               mean_rate_N=float(U.rate_N.mean()), mean_rate_L=float(U.rate_L.mean()))
    A = U.groupby("subject_id").apply(lambda g: g.rate_L.mean() / g.rate_N.mean(), include_groups=False)
    out["animal_ratio"] = tci(A.values); out["animal_ratio_each"] = {k: float(v) for k, v in A.items()}
    return out

b1 = same_trial(W_SAME_TRIAL); b1.to_csv(os.path.join(BM, "same_trial_units_20_120ms.tsv"), sep="\t", index=False)
b2 = same_trial((0.092, 0.192)); b2.to_csv(os.path.join(BM, "same_trial_units_92_192ms.tsv"), sep="\t", index=False)
same = dict(primary_20_120=bench_summary(b1, "wide units, >=5 L and >=5 N trials, [20,120] ms after pole withdrawal"),
            shifted_92_192=bench_summary(b2, "same, window shifted by 72 ms (upper onset offset seen in one whole-cell file)"),
            published=dict(source="Guo et al. 2017 Nature 545:181-186, ALM photoinhibition, VM/VAL units with >=5 trials", ratio_percent_of_control=25, inhibited=190, total=201, significantly_inhibited=139))
print("SAME-TRIAL", json.dumps({k: {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if a not in ("animal_ratio", "animal_ratio_each")} for k, v in same.items() if k != "published"}, indent=0)[:1500])
print("animal ratio", same["primary_20_120"]["animal_ratio"])

# behaviour benchmark: performance on L vs N trials by instruction (animal level)
beh = []
for s in coh:
    t, u, _ = load_session(s)
    for lab, st in (("L", "L"), ("N", "N")):
        g = t[(t.status == st) & t.performed & t.active]
        for ins in ("R", "L"):
            h = g[g.instr == ins]; c = (h.response == "correct").sum(); i = (h.response == "incorrect").sum()
            beh.append(dict(session=s, subject_id=t.subject_id.iloc[0], light=lab, instr=ins, correct=int(c), incorrect=int(i), early=int((h.response == "early lick").sum()), noresp=int((h.response == "no response").sum()), n=len(h)))
beh = pd.DataFrame(beh); beh.to_csv(os.path.join(BM, "same_trial_behaviour_sessions.tsv"), sep="\t", index=False)
ba = beh.groupby(["subject_id", "light", "instr"])[["correct", "incorrect", "early", "noresp", "n"]].sum().reset_index()
ba["perf"] = ba.correct / (ba.correct + ba.incorrect)
bw = ba.pivot_table(index=["subject_id", "instr"], columns="light", values="perf").reset_index(); bw["diff"] = bw["L"] - bw["N"]
bw.to_csv(os.path.join(BM, "same_trial_behaviour_animals.tsv"), sep="\t", index=False)
behsum = {}
for ins in ("R", "L"):
    d = bw[bw.instr == ins]; behsum[f"instr_{ins}"] = dict(perf_L=float(d.L.mean()), perf_N=float(d.N.mean()), diff=tci(d["diff"].values), p_t=float(stats.ttest_1samp(d["diff"].values, 0).pvalue), n_pos=int((d["diff"] > 0).sum()))
for k in ("early", "noresp"):
    g = ba.groupby(["subject_id", "light"]).apply(lambda x: x[k].sum() / x.n.sum(), include_groups=False).unstack(); behsum[f"{k}_rate"] = dict(L=float(g.L.mean()), N=float(g.N.mean()), diff=tci((g.L - g.N).values))
json.dump(dict(same_trial_rates=same, same_trial_behaviour=behsum), open(os.path.join(BM, "benchmark_summary.json"), "w"), indent=1, default=str)
print("BEHAVIOUR", json.dumps({k: {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if a != "diff"} for k, v in behsum.items()}), "\n  diff R:", {k: round(v, 3) for k, v in behsum["instr_R"]["diff"].items()}, "\n  diff L:", {k: round(v, 3) for k, v in behsum["instr_L"]["diff"].items()})

# ------------------------------------------------------------------ 7.2 next-trial checks on valid pairs
pairs = pd.read_csv(os.path.join(PR, "pairs.tsv"), sep="\t")
# E5 behaviour on targets (performed by construction)
rows = []
for (a, cl, ins), g in pairs.groupby(["subject_id", "hist_class", "instr"]):
    c = (g.response == "correct").sum(); i = (g.response == "incorrect").sum()
    rows.append(dict(subject_id=a, hist_class=cl, instr=ins, perf=c / max(c + i, 1), early=(g.response == "early lick").mean(), noresp=(g.response == "no response").mean(), n=len(g), n_correct=int(c), n_incorrect=int(i)))
E5 = pd.DataFrame(rows)
e5 = {}
for m in ("perf", "early", "noresp"):
    w = E5.pivot_table(index=["subject_id", "instr"], columns="hist_class", values=m).reset_index()
    w["diff"] = w.PL - w.PN
    if m == "perf":
        per_animal = w.groupby("subject_id")["diff"].mean()          # instruction-balanced: mean of R and L differences
    else:
        per_animal = w.groupby("subject_id")["diff"].mean()
    e5[m] = dict(PL=float(w.groupby("subject_id").PL.mean().mean()), PN=float(w.groupby("subject_id").PN.mean().mean()), diff=tci(per_animal.values), each={k: float(v) for k, v in per_animal.items()})
E5.to_csv(os.path.join(PR, "E5_behaviour_by_animal.tsv"), sep="\t", index=False)

# E4 rates on valid pairs (primary window), wide-spiking units meeting the rate rule; and other windows (descriptive)
def e4_rates(win, label, units="wide_rate1"):
    rows = []
    for s in coh:
        t, u, spikes = load_session(s)
        perfN = ((t.status == "N") & t.performed & t.active).values
        X1 = counts(spikes, t.pole_out_time.values, W_PRIMARY[0], W_PRIMARY[1]) / (W_PRIMARY[1] - W_PRIMARY[0])
        rate = np.nanmean(X1[perfN], axis=0)
        um = (u.cell_type.values == "Wide width spiking") & (rate >= MIN_RATE)
        if um.sum() < MIN_UNITS: continue
        cls = history_class(t, "twoback").values
        if win[0] == "pre":          # prestimulus window of the target: relative to pole_in of the target (descriptive; already after the intervention)
            X = counts([spikes[i] for i in np.where(um)[0]], t.pole_in_time.values, -win[1], 0.0) / win[1]
        else:
            X = counts([spikes[i] for i in np.where(um)[0]], t.pole_out_time.values, win[0], win[1]) / (win[1] - win[0])
        ins = t.instr.values
        for k, j in enumerate(np.where(um)[0]):
            m = {}
            for c in ("PL", "PN"):
                v = []
                for i_ in ("R", "L"):
                    sel = (cls == c) & (ins == i_) & np.isfinite(X[:, k])
                    if sel.sum() < MIN_CELL: v = None; break
                    v.append(X[sel, k].mean())
                if v is None: m = None; break
                m[c] = np.mean(v)
            if m is None: continue
            rows.append(dict(session=s, subject_id=t.subject_id.iloc[0], unit=int(u.id.values[j]), rate_PL=m["PL"], rate_PN=m["PN"], diff=m["PL"] - m["PN"]))
    U = pd.DataFrame(rows)
    A = U.groupby("subject_id").agg(diff=("diff", "mean"), rate_PN=("rate_PN", "mean"), rate_PL=("rate_PL", "mean"), units=("unit", "count"))
    A["rel"] = A["diff"] / A.rate_PN
    out = dict(label=label, units=int(len(U)), animals=int(len(A)), diff_spikes_per_s=tci(A["diff"].values), rate_PN_mean=float(A.rate_PN.mean()), rel_change=tci(A.rel.values), each={k: float(v) for k, v in A["diff"].items()})
    return out, U, A
e4 = {}
for nm, win in (("W1_late_delay_0.65-1.25", W_PRIMARY), ("S1_0.30-1.25", W_SENS["S1"]), ("S2_early_0-0.6", W_SENS["S2"]), ("pre_trial_baseline_0.5s_before_pole_in_(after_intervention)", ("pre", 0.5))):
    o, U, A = e4_rates(win, nm); e4[nm] = o
    if nm.startswith("W1"): U.to_csv(os.path.join(PR, "E4_units_W1.tsv"), sep="\t", index=False); A.to_csv(os.path.join(PR, "E4_animals_W1.tsv"), sep="\t")
    print("E4", nm, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in o["diff_spikes_per_s"].items()}, "rel", {k: round(v, 3) for k, v in o["rel_change"].items() if k in ("mean", "lo", "hi")})

# ------------------------------------------------------------------ selection / balance diagnostics
T = load_status().sort_values(["session", "pos"]).reset_index(drop=True)
# rows whose t-2 is N, t-1 in {L,N} performed, t status N and active, consecutive ids (target row may be non-performed)
c1 = (T.id - T.id_m1 == 1) & (T.id_m1 - T.id_m2 == 1)
sel = (T.status == "N") & T.active & c1 & (T.status_m2 == "N") & T.status_m1.isin(["L", "N"]) & T.perf_m1.fillna(False).astype(bool) & T.perf_m2.fillna(False).astype(bool) & T.act_m1.fillna(False).astype(bool)
Tn = T[sel].copy(); Tn["cls"] = np.where(Tn.status_m1 == "L", "PL", "PN")
sa = Tn.groupby(["subject_id", "cls"]).agg(rows=("performed", "size"), performed=("performed", "sum")).reset_index()
sa["p_performed"] = sa.performed / sa.rows
sw = sa.pivot_table(index="subject_id", columns="cls", values="p_performed"); sw["diff"] = sw.PL - sw.PN
selection = dict(p_next_row_performed=dict(PL=float(sw.PL.mean()), PN=float(sw.PN.mean()), diff=tci(sw["diff"].values), n_rows_PL=int(sa[sa.cls == "PL"].rows.sum()), n_rows_PN=int(sa[sa.cls == "PN"].rows.sum()),
                                           nonperformed_PL=int(sa[sa.cls == "PL"].rows.sum() - sa[sa.cls == "PL"].performed.sum()), nonperformed_PN=int(sa[sa.cls == "PN"].rows.sum() - sa[sa.cls == "PN"].performed.sum())))
sa.to_csv(os.path.join(PR, "selection_next_row_performed.tsv"), sep="\t", index=False)
# balance among valid pairs (pre-light covariates and post-light descriptors)
P = pairs.copy(); P["frac_pos"] = P.pos / P.groupby("session").pos.transform("max")
T2 = T[["session", "pos", "response", "resp_m2" if "resp_m2" in T.columns else "response"]].copy()
P = P.merge(T[["session", "pos", "resp_m2", "instr_m2"]], on=["session", "pos"], how="left")
def animal_diff(f):
    g = P.groupby(["subject_id", "hist_class"]).apply(f, include_groups=False).unstack(); d = (g.PL - g.PN); return tci(d.values)
bal = dict(frac_position=animal_diff(lambda x: x.frac_pos.mean()), target_instr_R_share=animal_diff(lambda x: (x.instr == "R").mean()), prev_instr_R_share=animal_diff(lambda x: (x.instr_m1 == "R").mean()),
           prev2_early_lick_share=animal_diff(lambda x: (x.resp_m2 == "early lick").mean()), prev2_correct_share=animal_diff(lambda x: (x.resp_m2 == "correct").mean()),
           prev_correct_share_postlight=animal_diff(lambda x: (x.resp_m1 == "correct").mean()), prev_incorrect_share_postlight=animal_diff(lambda x: (x.resp_m1 == "incorrect").mean()),
           prev_early_share_postlight=animal_diff(lambda x: (x.resp_m1 == "early lick").mean()), start_to_start_prev_to_target_s=animal_diff(lambda x: x.d1.median()))
json.dump(dict(E4=e4, E5=e5, selection=selection, balance=bal, pair_counts=dict(PL=int((pairs.hist_class == "PL").sum()), PN=int((pairs.hist_class == "PN").sum()))), open(os.path.join(PR, "checks_summary.json"), "w"), indent=1, default=str)
print("E5", {m: (round(v["PL"], 3), round(v["PN"], 3), {k: round(x, 3) for k, x in v["diff"].items() if k in ("mean", "lo", "hi")}) for m, v in e5.items()})
print("SELECTION", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in selection["p_next_row_performed"].items() if k != "diff"}, {k: round(x, 3) for k, x in selection["p_next_row_performed"]["diff"].items() if k in ("mean", "lo", "hi")})
for k, v in bal.items(): print("BAL", k, {a: round(b, 3) for a, b in v.items() if a in ("mean", "lo", "hi")})
