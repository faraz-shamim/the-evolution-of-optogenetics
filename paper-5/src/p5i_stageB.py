"""Stage B (history labels joined): primary contrast, bootstrap intervals, LOAO, negative control, placebo calibration, sensitivity set.
Protocol v1 sections 5-9. Run: python -I src/p5i_stageB.py [primary|nc|placebo|sens|all]"""
import os, sys, json, time
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *

OUT = os.path.join(HERE, "..", "results", "endpoint"); os.makedirs(OUT, exist_ok=True)
COH = None
def cohort_sessions():
    return load_status().session.unique().tolist()

PRIMARY = dict(window=W_PRIMARY, units="wide_rate1", train="ref", target="all", hist="twoback", K=K_BLOCKS, shrink=True)

def run_scores(spec, nc=False):
    S = []; D = []
    for s in cohort_sessions():
        sp = dict(spec); sp["nc"] = nc
        sc, dg = score_session(s, sp); D.append(dg)
        if sc is not None and len(sc): S.append(sc)
    S = pd.concat(S, ignore_index=True) if S else pd.DataFrame()
    if len(S):
        S = S.drop(columns=["session_class_key"], errors="ignore")
        S = join_history(S, spec)
        S = S[S.hist_class.isin(["PL", "PN"])].reset_index(drop=True)
    return S, pd.DataFrame(D)

# ---------- fast array contrast (for bootstrap / permutations)
def arr_contrast(cls, ins, sc):
    """cls: 1=PL 0=PN ; ins: 1=R 0=L ; returns (delta, neff, offdiff) or None"""
    n = {}; m = {}
    for c in (0, 1):
        for i in (0, 1):
            msk = (cls == c) & (ins == i); k = msk.sum()
            if k < MIN_CELL: return None
            n[(c, i)] = k; m[(c, i)] = sc[msk].mean()
    D1 = m[(1, 1)] - m[(1, 0)]; D0 = m[(0, 1)] - m[(0, 0)]
    neff = 1.0 / sum(1.0 / v for v in n.values())
    off = 0.5 * (m[(1, 1)] + m[(1, 0)]) - 0.5 * (m[(0, 1)] + m[(0, 0)])
    return D1 - D0, neff, off

def prep(S, col):
    out = {}
    for s, g in S.sort_values(["session", "pos"]).groupby("session"):
        out[s] = dict(subj=g.subject_id.iloc[0], cls=(g.hist_class.values == "PL").astype(int), ins=(g.instr.values == "R").astype(int), sc=g[col].values, pos=g.pos.values)
    return out

def animal_from_sessions(P, key="delta", weights="neff"):
    by = {}
    for s, d in P.items():
        r = arr_contrast(d["cls"], d["ins"], d["sc"])
        if r is None: continue
        by.setdefault(d["subj"], []).append(r)
    res = {}
    for a, lst in by.items():
        w = np.array([x[1] for x in lst]) if weights == "neff" else np.ones(len(lst))
        res[a] = float(np.average([x[0] for x in lst], weights=w))
    return res

def block_starts(rng, m, block, nb):
    """start indices of nb moving blocks of length `block` in a series of length m; the last full-block start (m - block) is admissible
    (the exclusive upper bound m - block was an off-by-one found in review and corrected)."""
    return rng.integers(0, max(m - block + 1, 1), nb)

def block_bootstrap_animals(P, rng, nboot=N_BOOT, block=BOOT_BLOCK):
    """moving-block bootstrap within sessions; returns dict animal -> array of animal-level deltas"""
    subj = sorted(set(d["subj"] for d in P.values()))
    out = {a: [] for a in subj}
    for b in range(nboot):
        by = {}
        for s, d in P.items():
            m = len(d["cls"]); nb = int(np.ceil(m / block))
            starts = block_starts(rng, m, block, nb)
            ix = np.concatenate([np.arange(st, min(st + block, m)) for st in starts])[:m]
            r = arr_contrast(d["cls"][ix], d["ins"][ix], d["sc"][ix])
            if r is None: continue
            by.setdefault(d["subj"], []).append(r)
        for a in subj:
            if a in by: out[a].append(np.average([x[0] for x in by[a]], weights=[x[1] for x in by[a]]))
    return {a: np.array(v) for a, v in out.items()}

def summarise(S, col, label, boot=False, rng=None, margin=MARGIN):
    S_t, A = animal_table(S, col)
    if len(A) == 0: return dict(label=label, n_animals=0), A, S_t
    cs = cohort_summary(A.delta.values, margin)
    cs.update(label=label, col=col, n_animals=len(A), n_sessions=int(len(S_t)), n_pairs_PL=int(A.n_PL.sum()), n_pairs_PN=int(A.n_PN.sum()),
              D_PN_mean=float(A.D_PN.mean()), D_PN_min=float(A.D_PN.min()), D_PL_mean=float(A.D_PL.mean()), offset_diff_mean=float(A.off_diff.mean()))
    return cs, A, S_t

def loao(A):
    rows = []
    for a in A.subject_id:
        v = A[A.subject_id != a].delta.values
        c = cohort_summary(v)
        rows.append(dict(left_out=a, n=c["n"], mean=c["mean"], ci95_lo=c["ci95_lo"], ci95_hi=c["ci95_hi"]))
    return pd.DataFrame(rows)

def primary():
    rng = np.random.default_rng(SEED)
    S, D = run_scores(PRIMARY)
    S.to_csv(os.path.join(OUT, "scores_primary.tsv.gz"), sep="\t", index=False)
    res = {}
    for col, nm in (("s_scaled", "E1_scaled_SD"), ("s_raw", "E2_raw")):
        cs, A, St = summarise(S, col, nm)
        A.to_csv(os.path.join(OUT, f"primary_{nm}_animals.tsv"), sep="\t", index=False)
        St.to_csv(os.path.join(OUT, f"primary_{nm}_sessions.tsv"), sep="\t", index=False)
        res[nm] = cs
        if col == "s_scaled":
            P = prep(S, col); bs = block_bootstrap_animals(P, rng)
            ab = []
            for a in A.subject_id:
                v = bs[a]; ab.append(dict(subject_id=a, delta=float(A[A.subject_id == a].delta.iloc[0]), boot_lo=float(np.quantile(v, 0.025)), boot_hi=float(np.quantile(v, 0.975)), boot_sd=float(v.std(ddof=1)), n_boot=len(v)))
            ab = pd.DataFrame(ab); ab.to_csv(os.path.join(OUT, "primary_animal_bootstrap.tsv"), sep="\t", index=False)
            loao(A).to_csv(os.path.join(OUT, "primary_loao.tsv"), sep="\t", index=False)
            # readout-passing subset (G5)
            Ar = pd.read_csv(os.path.join(OUT, "stageA_animal_readout.tsv"), sep="\t")
            ok = Ar[Ar.auc >= 0.55].subject_id.tolist()
            res["E1_readout_pass_subset"] = cohort_summary(A[A.subject_id.isin(ok)].delta.values); res["E1_readout_pass_subset"]["animals"] = ok
            # offset E3
            res["E3_offset"] = cohort_summary(A.off_diff.values)
            # inverse-variance cohort estimate from bootstrap variances
            w = 1.0 / ab.boot_sd.values ** 2; mu = float(np.sum(w * ab.delta.values) / w.sum())
            res["E1_inverse_variance_cohort"] = dict(mean=mu, se=float(1 / np.sqrt(w.sum())), weights=dict(zip(ab.subject_id, (w / w.sum()).round(3))))
            res["sessions_diag"] = dict(scored=int(D.status.eq("ok").sum()), too_few_units=int(D.status.eq("too_few_units").sum()), folds_ok=int(D.folds_ok.sum()), folds_skipped=int(D.folds_skipped.sum()))
            print(ab.round(3).to_string())
    json.dump(res, open(os.path.join(OUT, "primary_summary.json"), "w"), indent=1, default=str)
    for k in ("E1_scaled_SD", "E2_raw", "E1_readout_pass_subset", "E3_offset", "E1_inverse_variance_cohort"):
        print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in res[k].items() if a in ("mean", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "p_signflip", "equivalent", "n", "D_PN_mean", "D_PN_min", "se", "animals")})
    return S

def nc_analysis():
    S, D = run_scores(PRIMARY, nc=True)
    S.to_csv(os.path.join(OUT, "scores_negative_control.tsv.gz"), sep="\t", index=False)
    cs, A, St = summarise(S, "s_scaled", "NC_sample_epoch_t-1")
    A.to_csv(os.path.join(OUT, "negcontrol_animals.tsv"), sep="\t", index=False)
    cr, _, _ = summarise(S, "s_raw", "NC_raw")
    json.dump(dict(scaled=cs, raw=cr), open(os.path.join(OUT, "negcontrol_summary.json"), "w"), indent=1, default=str)
    # readout quality of NC axis (AUC of instruction of t-1 in sample window)
    rows = []
    for a, g in S.groupby("subject_id"):
        y = (g.instr == "R").values.astype(int); r = stats.rankdata(g.s_scaled.values)
        rows.append(dict(subject_id=a, auc=float((r[y == 1].sum() - (y == 1).sum() * ((y == 1).sum() + 1) / 2) / ((y == 1).sum() * (y == 0).sum()))))
    print("NC:", {k: round(v, 4) for k, v in cs.items() if k in ("mean", "ci95_lo", "ci95_hi", "p_signflip", "n")}, "| NC AUC per animal", pd.DataFrame(rows).auc.round(2).tolist())
    print(A[["subject_id", "delta", "D_PN"]].round(3).to_string())

def placebo():
    rng = np.random.default_rng(SEED + 1)
    S = pd.read_csv(os.path.join(OUT, "scores_primary.tsv.gz"), sep="\t")
    P = prep(S, "s_scaled")
    obs = animal_from_sessions(P); obs_mean = np.mean(list(obs.values()))
    # label permutation within blocks of PERM_BLOCK targets (session-wise)
    cm = []; rej95 = 0; eq90 = 0; used = 0
    for b in range(N_PERM):
        Q = {}
        for s, d in P.items():
            cl = d["cls"].copy()
            for k in range(0, len(cl), PERM_BLOCK):
                cl[k:k + PERM_BLOCK] = rng.permutation(cl[k:k + PERM_BLOCK])
            Q[s] = dict(d, cls=cl)
        a = animal_from_sessions(Q)
        if len(a) < 5: continue
        v = np.array(list(a.values())); c = cohort_summary_fast(v)
        cm.append(c["mean"]); used += 1; rej95 += (c["ci95_lo"] > 0 or c["ci95_hi"] < 0); eq90 += c["equivalent"]
    cm = np.array(cm)
    perm = dict(n=int(used), observed_cohort_mean=float(obs_mean), null_sd=float(cm.std(ddof=1)), null_abs95=float(np.quantile(np.abs(cm), 0.95)),
                p_perm=float((1 + np.sum(np.abs(cm) >= abs(obs_mean))) / (1 + len(cm))), false_exclusion_rate_95CI=float(rej95 / used), equivalence_rate_at_margin=float(eq90 / used))
    # placebo split among PN pairs only
    cm2 = []; rej2 = 0; eq2 = 0; used2 = 0
    PN = {}
    for s, d in P.items():
        k = d["cls"] == 0
        PN[s] = dict(subj=d["subj"], cls=d["cls"][k], ins=d["ins"][k], sc=d["sc"][k], pos=d["pos"][k], q=float(d["cls"].mean()))
    for b in range(N_SPLIT):
        Q = {}
        for s, d in PN.items():
            m = len(d["cls"]); cl = np.zeros(m, int)
            for k in range(0, m, PERM_BLOCK):
                n = min(PERM_BLOCK, m - k); npl = int(round(d["q"] * n)); sel = rng.choice(n, npl, replace=False); cl[k + sel] = 1
            Q[s] = dict(d, cls=cl)
        a = animal_from_sessions(Q)
        if len(a) < 5: continue
        c = cohort_summary_fast(np.array(list(a.values()))); cm2.append(c["mean"]); used2 += 1; rej2 += (c["ci95_lo"] > 0 or c["ci95_hi"] < 0); eq2 += c["equivalent"]
    cm2 = np.array(cm2)
    split = dict(n=int(used2), null_sd=float(cm2.std(ddof=1)), null_abs95=float(np.quantile(np.abs(cm2), 0.95)), false_exclusion_rate_95CI=float(rej2 / used2), equivalence_rate_at_margin=float(eq2 / used2))
    np.savez(os.path.join(OUT, "placebo_null_draws.npz"), label_permutation=cm, placebo_split=cm2)
    json.dump(dict(label_permutation=perm, placebo_split_PN=split), open(os.path.join(OUT, "placebo_summary.json"), "w"), indent=1)
    print("label permutation:", {k: round(v, 4) for k, v in perm.items()}); print("placebo split:", {k: round(v, 4) for k, v in split.items()})

def cohort_summary_fast(v, margin=MARGIN):
    n = len(v); m = v.mean(); se = v.std(ddof=1) / np.sqrt(n)
    t95 = stats.t.ppf(0.975, n - 1); t90 = stats.t.ppf(0.95, n - 1)
    return dict(mean=m, ci95_lo=m - t95 * se, ci95_hi=m + t95 * se, equivalent=bool(m - t90 * se > -margin and m + t90 * se < margin))

def sens():
    specs = {"primary": {}, "S1_window_0.30-1.25": dict(window=W_SENS["S1"]), "S2_window_0-0.6": dict(window=W_SENS["S2"]), "S3_window_0-1.25": dict(window=W_SENS["S3"]),
             "S4_units_wide_all_rates": dict(units="wide_all"), "S5_units_all_classes_rate1": dict(units="all_rate1"), "S6_train_all_noLight": dict(train="allN"),
             "S7_train_correct_only": dict(train="ref_correct"), "S8_targets_correct_only": dict(target="correct"), "S9_targets_no_early_lick": dict(target="no_early"),
             "S10_history_oneback": dict(hist="oneback"), "S11_K10": dict(K=10), "S12_unshrunk_axis": dict(shrink=False), "S15_sessions_ge6_units": dict(min_units=6)}
    rows = []
    for nm, ch in specs.items():
        sp = {**PRIMARY, **ch}
        S, D = run_scores(sp)
        cs, A, St = summarise(S, "s_scaled", nm)
        rows.append({k: cs.get(k) for k in ("label", "n_animals", "n_sessions", "n_pairs_PL", "n_pairs_PN", "mean", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "p_signflip", "D_PN_mean", "D_PN_min", "equivalent")})
        print(nm, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items() if k in ("n_animals", "mean", "ci95_lo", "ci95_hi", "D_PN_mean")})
        if nm == "primary":
            # S13 block-stratified and S14 position-adjusted and S16 equal-session weights use primary scores
            Sp = S
    # S13 block-stratified
    def blockstrat(Sx):
        rows_b = []
        for (s, b), g in Sx.groupby(["session", "block"]):
            r = session_contrast(g, "s_scaled")
            if r: rows_b.append(dict(subject_id=g.subject_id.iloc[0], session=s, delta=r["delta"], neff=r["neff"]))
        B = pd.DataFrame(rows_b)
        A_ = B.groupby("subject_id").apply(lambda g: np.average(g.delta, weights=g.neff), include_groups=False)
        return A_
    A13 = blockstrat(Sp); c = cohort_summary(A13.values); c["label"] = "S13_block_stratified"; c["n_animals"] = len(A13)
    rows.append({k: c.get(k) for k in ("label", "n_animals", "mean", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "p_signflip", "equivalent")})
    print("S13", round(c["mean"], 3), round(c["ci95_lo"], 3), round(c["ci95_hi"], 3))
    # S14 position-adjusted: residualise scores on centred position within session x instruction
    Sx = Sp.copy(); Sx["s_adj"] = np.nan
    for (s, i), g in Sx.groupby(["session", "instr"]):
        if len(g) < 10: Sx.loc[g.index, "s_adj"] = g.s_scaled - g.s_scaled.mean() + g.s_scaled.mean(); continue
        sl, ic, *_ = stats.linregress(g.pos.values - g.pos.mean(), g.s_scaled.values)
        Sx.loc[g.index, "s_adj"] = g.s_scaled.values - sl * (g.pos.values - g.pos.mean())
    cs, A, St = summarise(Sx, "s_adj", "S14_position_adjusted")
    rows.append({k: cs.get(k) for k in ("label", "n_animals", "n_sessions", "mean", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "p_signflip", "equivalent")})
    print("S14", round(cs["mean"], 3), round(cs["ci95_lo"], 3), round(cs["ci95_hi"], 3))
    # S16 equal session weights within animal
    St, A_ = animal_table(Sp, "s_scaled"); A16 = St.groupby("subject_id").delta.mean(); c = cohort_summary(A16.values); c["label"] = "S16_equal_session_weights"; c["n_animals"] = len(A16)
    rows.append({k: c.get(k) for k in ("label", "n_animals", "mean", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "p_signflip", "equivalent")})
    print("S16", round(c["mean"], 3), round(c["ci95_lo"], 3), round(c["ci95_hi"], 3))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "sensitivity_set.tsv"), sep="\t", index=False)

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    if what in ("primary", "all"): primary()
    if what in ("nc", "all"): nc_analysis()
    if what in ("placebo", "all"): placebo()
    if what in ("sens", "all"): sens()
    print(f"done {what} in {time.time()-t0:.0f}s")
