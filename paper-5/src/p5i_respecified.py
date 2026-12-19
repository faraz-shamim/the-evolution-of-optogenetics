"""Re-specified readout (post-review amendment 2): (i) windows outside the stored spike interval are missing, not zero ('cover');
(ii) the unit rate screen is computed inside each training partition only ('train'). Reports the frozen specification beside the three
re-specified variants, plus: reference-class readout quality, negative control, animal-level bootstrap on the re-specified readout,
bootstrap support/block-length sensitivity, same-row S13 comparison with per-fold cell counts, outcome-restricted readout quality and
E4, and observation-coverage counts. Run: python -I src/p5i_respecified.py"""
import os, sys, json, time
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *
import p5i_stageB as B

OUT = os.path.join(HERE, "..", "results", "respecified"); os.makedirs(OUT, exist_ok=True)
t0 = time.time()
coh = load_status().session.unique().tolist()
BASE = dict(B.PRIMARY)
VARIANTS = {"frozen": {}, "cover": dict(cover=True), "train_screen": dict(screen="train"), "cover_train_screen": dict(cover=True, screen="train"), "cover_min_train_screen": dict(cover=True, screen="train", horizon=4.98)}

def auc_pn(S, cls="PN"):
    """per-animal AUC of the held-out score for the instruction among scored targets of one history class, pooled over the animal's targets"""
    rows = []
    for a, g in S[S.hist_class == cls].groupby("subject_id"):
        y = (g.instr == "R").values.astype(int)
        if y.sum() < 5 or (1 - y).sum() < 5: continue
        r = stats.rankdata(g.s_scaled.values)
        rows.append(dict(subject_id=a, n=len(g), auc=float((r[y == 1].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (1 - y).sum()))))
    return pd.DataFrame(rows)

def tci(v, level=0.95):
    v = np.asarray(v, float); n = len(v); m = v.mean(); se = v.std(ddof=1) / np.sqrt(n); tq = stats.t.ppf(0.5 + level / 2, n - 1)
    return dict(n=n, mean=float(m), lo=float(m - tq * se), hi=float(m + tq * se))

def one_variant(name, ch):
    spec = {**BASE, **ch}
    S, D = B.run_scores(spec)
    cs, A, St = B.summarise(S, "s_scaled", name)
    ap = auc_pn(S, "PN"); al = auc_pn(S, "PL")
    nfold = S.groupby("session").block.nunique()
    e1_sess = set(St.session) if len(St) else set()
    res = dict(variant=name, spec={k: str(v) for k, v in ch.items()}, sessions_scored=int(S.session.nunique()), targets_scored=int(len(S)),
               folds_scored=int(S.groupby(["session", "block"]).ngroups), folds_ok=int(D.folds_ok.sum()), folds_skipped=int(D.folds_skipped.sum()),
               sessions_e1=int(len(St)), folds_e1=int(nfold[nfold.index.isin(e1_sess)].sum()), animals=int(cs.get("n_animals", 0)),
               n_PL=int(cs.get("n_pairs_PL", 0)), n_PN=int(cs.get("n_pairs_PN", 0)),
               E1_mean=cs["mean"], E1_ci95_lo=cs["ci95_lo"], E1_ci95_hi=cs["ci95_hi"], E1_ci90_lo=cs["ci90_lo"], E1_ci90_hi=cs["ci90_hi"], E1_p_signflip=cs["p_signflip"],
               D_PN_mean=cs["D_PN_mean"], D_PN_min=cs["D_PN_min"], D_PL_mean=cs["D_PL_mean"],
               PN_auc_mean=float(ap.auc.mean()), PN_auc_min=float(ap.auc.min()), PN_auc_max=float(ap.auc.max()), PN_animals_ge055=int((ap.auc >= 0.55).sum()), PN_animals=int(len(ap)),
               PL_auc_mean=float(al.auc.mean()), PL_animals_ge055=int((al.auc >= 0.55).sum()), mean_units_per_session=float(D[D.status == "ok"].n_units.mean()))
    c = B.loao(A); res["loao_min"] = float(c["mean"].min()); res["loao_max"] = float(c["mean"].max())
    e3 = tci(A.off_diff.values); res.update(E3_mean=e3["mean"], E3_lo=e3["lo"], E3_hi=e3["hi"], E3_n=e3["n"])   # instruction-averaged offset (previous light minus no-light), equal animal weights
    A.to_csv(os.path.join(OUT, f"{name}_animals.tsv"), sep="\t", index=False); St.to_csv(os.path.join(OUT, f"{name}_sessions.tsv"), sep="\t", index=False)
    ap.to_csv(os.path.join(OUT, f"{name}_auc_PN_by_animal.tsv"), sep="\t", index=False)
    # negative control on the same specification
    Snc, Dnc = B.run_scores(spec, nc=True)
    cn, An, _ = B.summarise(Snc, "s_scaled", name + "_nc")
    res.update(NC_mean=cn["mean"], NC_lo=cn["ci95_lo"], NC_hi=cn["ci95_hi"], NC_n=int(cn["n_animals"]), NC_p_signflip=cn["p_signflip"])
    print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res.items() if k in ("sessions_scored", "targets_scored", "sessions_e1", "folds_e1", "n_PL", "n_PN", "E1_mean", "E1_ci95_lo", "E1_ci95_hi", "PN_auc_mean", "PN_animals_ge055", "D_PN_mean", "NC_mean", "NC_lo", "NC_hi")}, f"({time.time()-t0:.0f}s)", flush=True)
    return res, S, D

results, scores = {}, {}
for nm, ch in VARIANTS.items():
    r, S, D = one_variant(nm, ch); results[nm] = r; scores[nm] = S
    S.to_csv(os.path.join(OUT, f"scores_{nm}.tsv.gz"), sep="\t", index=False)
    D.to_csv(os.path.join(OUT, f"diag_{nm}.tsv"), sep="\t", index=False)
pd.DataFrame(results.values()).to_csv(os.path.join(OUT, "variant_summary.tsv"), sep="\t", index=False)
# support of each variant relative to the frozen specification (scored targets are identified by session and trial position)
support = {}
fz_t = set(zip(scores["frozen"].session, scores["frozen"].pos)); fz_f = set(zip(scores["frozen"].session, scores["frozen"].block))
for nm in ("cover", "train_screen", "cover_train_screen", "cover_min_train_screen"):
    v_t = set(zip(scores[nm].session, scores[nm].pos)); v_f = set(zip(scores[nm].session, scores[nm].block))
    support[nm] = dict(targets_dropped=len(fz_t - v_t), targets_added=len(v_t - fz_t), targets_shared=len(fz_t & v_t), folds_new=len(v_f - fz_f), folds_lost=len(fz_f - v_f))
print("support vs frozen", json.dumps(support), flush=True)

# ------------------------------------------------------------------ observation coverage of the frozen target and training sets
rows = []
for s in coh:
    t, u, spikes = load_session(s)
    cls = history_class(t, "twoback").values
    tg = cls != ""
    prevN_perf = (t.status_m1 == "N").values & t.perf_m1.fillna(False).astype(bool).values
    ref = ((t.status == "N") & t.performed & t.active).values & prevN_perf
    allN = ((t.status == "N") & t.performed & t.active).values
    for lab, win, anchor in (("W1", W_PRIMARY, "pole_out_time"), ("NC", W_NC_REL_POLE_IN, "pole_in_time"), ("same_trial", W_SAME_TRIAL, "pole_out_time")):
        ok = obs_mask(t, t[anchor].values, win[0], win[1])
        for sel_name, sel in (("target_PL", tg & (cls == "PL")), ("target_PN", tg & (cls == "PN")), ("reference_train", ref), ("allN_performed", allN),
                              ("light_performed", ((t.status == "L") & t.performed & t.active).values)):
            for rsp in ("all", "early lick", "correct", "incorrect", "no response"):
                m = sel & ((t.response.values == rsp) if rsp != "all" else True)
                rows.append(dict(session=s, window=lab, set=sel_name, response=rsp, n=int(m.sum()), n_unobserved=int((m & ~ok).sum())))
cov = pd.DataFrame(rows); cov.to_csv(os.path.join(OUT, "coverage_by_session.tsv"), sep="\t", index=False)
covs = cov.groupby(["window", "set", "response"])[["n", "n_unobserved"]].sum().reset_index(); covs.to_csv(os.path.join(OUT, "coverage_summary.tsv"), sep="\t", index=False)
print(covs[(covs.response.isin(["all", "early lick"]))].to_string(), flush=True)

# ------------------------------------------------------------------ fold cell counts and same-row S13 comparison (frozen readout)
Sp = scores["frozen"]
fc = Sp.groupby(["session", "block", "hist_class", "instr"]).size().unstack(["hist_class", "instr"], fill_value=0)
fc.columns = [f"{a}_{b}" for a, b in fc.columns]; fc = fc.reset_index()
for c in ("PL_R", "PL_L", "PN_R", "PN_L"):
    if c not in fc: fc[c] = 0
fc["valid_cells"] = (fc[["PL_R", "PL_L", "PN_R", "PN_L"]] >= MIN_CELL).all(axis=1)
fc.to_csv(os.path.join(OUT, "fold_cell_counts_primary.tsv"), sep="\t", index=False)
keep_fold = set(map(tuple, fc[fc.valid_cells][["session", "block"]].values))
Ssub = Sp[[ (s, b) in keep_fold for s, b in zip(Sp.session, Sp.block)]].copy()
cs_pool, A_pool, St_pool = B.summarise(Ssub, "s_scaled", "same_rows_pooled")
rows_b = []
for (s, b), g in Ssub.groupby(["session", "block"]):
    r = session_contrast(g, "s_scaled")
    if r: rows_b.append(dict(subject_id=g.subject_id.iloc[0], session=s, delta=r["delta"], neff=r["neff"]))
Bf = pd.DataFrame(rows_b)
A13 = Bf.groupby("subject_id").apply(lambda g: np.average(g.delta, weights=g.neff), include_groups=False)
c13 = B.cohort_summary(A13.values)
same_rows = dict(folds=int(len(keep_fold)), sessions=int(len({s for s, _ in keep_fold})), targets=int(len(Ssub)), pooled=dict(mean=cs_pool["mean"], lo=cs_pool["ci95_lo"], hi=cs_pool["ci95_hi"], n=cs_pool["n_animals"]),
                 within_fold=dict(mean=c13["mean"], lo=c13["ci95_lo"], hi=c13["ci95_hi"], n=c13["n"]))
print("same-row S13:", json.dumps(same_rows, default=float), flush=True)

# ------------------------------------------------------------------ bootstrap on the re-specified readout; support and block-length sensitivity
def boot_table(S, label, block, sessions=None, seed=0):
    P = B.prep(S, "s_scaled")
    if sessions is not None: P = {k: v for k, v in P.items() if k in sessions}
    rng = np.random.default_rng(SEED + 100 + seed)
    bs = B.block_bootstrap_animals(P, rng, nboot=N_BOOT, block=block)
    d = B.animal_from_sessions(P)
    rows = []
    for a in sorted(bs):
        v = bs[a]
        if a not in d or len(v) < 100: continue
        rows.append(dict(label=label, block=block, subject_id=a, delta=float(d[a]), boot_lo=float(np.quantile(v, 0.025)), boot_hi=float(np.quantile(v, 0.975)), boot_sd=float(v.std(ddof=1))))
    T = pd.DataFrame(rows)
    w = 1.0 / T.boot_sd.values ** 2
    T["iv_mean"] = float((w * T.delta.values).sum() / w.sum()); T["iv_se"] = float(1 / np.sqrt(w.sum()))
    return T

E1sess = set(pd.read_csv(os.path.join(OUT, "frozen_sessions.tsv"), sep="\t").session)
BT = []
for blk in (5, 10, 20):
    BT.append(boot_table(scores["frozen"], "frozen_all38", blk, None, seed=blk))
    BT.append(boot_table(scores["frozen"], "frozen_e1_sessions", blk, E1sess, seed=blk + 50))
BT.append(boot_table(scores["cover_train_screen"], "respecified_all", 10, None, seed=7))
BT = pd.concat(BT, ignore_index=True); BT.to_csv(os.path.join(OUT, "bootstrap_sensitivity.tsv"), sep="\t", index=False)
print(BT[BT.subject_id == BT.subject_id.iloc[0]].head(0).to_string())
print(BT.groupby(["label", "block"]).agg(iv=("iv_mean", "first"), se=("iv_se", "first")).round(4).to_string(), flush=True)
a4 = None
# span of 10 consecutive scored targets in trial positions
spans = []
for s, g in Sp.sort_values(["session", "pos"]).groupby("session"):
    p = g.pos.values
    for k in range(0, len(p) - BOOT_BLOCK + 1):
        spans.append(p[k + BOOT_BLOCK - 1] - p[k] + 1)
spans = np.array(spans)
boot_span = dict(median=float(np.median(spans)), q95=float(np.quantile(spans, 0.95)), max=int(spans.max()))
# frequency with which a session that is not in E1 re-enters via resampling (frozen scores, all 38 sessions): sessions failing the cell minimum in the observed data
P38 = B.prep(Sp, "s_scaled"); excl = [s for s in P38 if s not in E1sess]
rng = np.random.default_rng(SEED + 9); reenter = 0; nb = 2000
for b in range(nb):
    for s in excl:
        d = P38[s]; m = len(d["cls"]); nbk = int(np.ceil(m / BOOT_BLOCK)); starts = B.block_starts(rng, m, BOOT_BLOCK, nbk)
        ix = np.concatenate([np.arange(st, min(st + BOOT_BLOCK, m)) for st in starts])[:m]
        if B.arr_contrast(d["cls"][ix], d["ins"][ix], d["sc"][ix]) is not None: reenter += 1
print("excluded sessions", excl, "re-enter draws", reenter, flush=True)

# ------------------------------------------------------------------ outcome-restricted readout quality (frozen readout) and E4
rq = []
for tk in ("all", "correct", "no_early"):
    S_, _ = B.run_scores({**BASE, "target": tk})
    cs_, A_, St_ = B.summarise(S_, "s_scaled", tk)
    ap = auc_pn(S_, "PN")
    rq.append(dict(target_set=tk, sessions=int(len(St_)), animals=int(cs_["n_animals"]), n_PL=int(cs_["n_pairs_PL"]), n_PN=int(cs_["n_pairs_PN"]), E1_mean=cs_["mean"], E1_lo=cs_["ci95_lo"], E1_hi=cs_["ci95_hi"],
                   PN_auc_mean=float(ap.auc.mean()), PN_animals_ge055=int((ap.auc >= 0.55).sum()), PN_animals=int(len(ap))))
pd.DataFrame(rq).to_csv(os.path.join(OUT, "outcome_restricted_readout.tsv"), sep="\t", index=False)
print(pd.DataFrame(rq).round(3).to_string(), flush=True)

def e4(win, cover=False, target="all"):
    rows = []
    for s in coh:
        t, u, spikes = load_session(s)
        perfN = ((t.status == "N") & t.performed & t.active).values
        X1 = counts(spikes, t.pole_out_time.values, W_PRIMARY[0], W_PRIMARY[1]) / (W_PRIMARY[1] - W_PRIMARY[0])
        if cover: X1[~obs_mask(t, t.pole_out_time.values, W_PRIMARY[0], W_PRIMARY[1])] = np.nan
        rate = np.nanmean(X1[perfN], axis=0)
        um = (u.cell_type.values == "Wide width spiking") & (rate >= MIN_RATE)
        if um.sum() < MIN_UNITS: continue
        cls = history_class(t, "twoback").values
        tsel = np.ones(len(t), bool)
        if target == "correct": tsel = (t.response.values == "correct")
        if target == "no_early": tsel = (t.response.values != "early lick")
        sp = [spikes[i] for i in np.where(um)[0]]
        if win[0] == "pre":
            X = counts(sp, t.pole_in_time.values, -win[1], 0.0) / win[1]
            if cover: X[~obs_mask(t, t.pole_in_time.values, -win[1], 0.0)] = np.nan
        else:
            X = counts(sp, t.pole_out_time.values, win[0], win[1]) / (win[1] - win[0])
            if cover: X[~obs_mask(t, t.pole_out_time.values, win[0], win[1])] = np.nan
        ins = t.instr.values
        for k, j in enumerate(np.where(um)[0]):
            m = {}
            for c in ("PL", "PN"):
                v = []
                for i_ in ("R", "L"):
                    sel = (cls == c) & (ins == i_) & np.isfinite(X[:, k]) & tsel
                    if sel.sum() < MIN_CELL: v = None; break
                    v.append(X[sel, k].mean())
                if v is None: m = None; break
                m[c] = np.mean(v)
            if m is None: continue
            rows.append(dict(session=s, subject_id=t.subject_id.iloc[0], unit=int(u.id.values[j]), rate_PL=m["PL"], rate_PN=m["PN"], diff=m["PL"] - m["PN"]))
    U = pd.DataFrame(rows)
    A = U.groupby("subject_id").agg(diff=("diff", "mean"), rate_PN=("rate_PN", "mean"), units=("unit", "count")); A["rel"] = A["diff"] / A.rate_PN
    return dict(units=int(len(U)), animals=int(len(A)), diff=tci(A["diff"].values), rel=tci(A.rel.values), rate_PN_mean=float(A.rate_PN.mean()))
E4 = {"frozen_W1": e4(W_PRIMARY), "cover_W1": e4(W_PRIMARY, cover=True), "frozen_W1_correct_targets": e4(W_PRIMARY, target="correct"), "frozen_W1_no_early_targets": e4(W_PRIMARY, target="no_early"),
      "cover_W1_no_early_targets": e4(W_PRIMARY, cover=True, target="no_early"), "frozen_pre_pole": e4(("pre", 0.5)), "cover_pre_pole": e4(("pre", 0.5), cover=True),
      "frozen_w030_125": e4((0.30, 1.25)), "cover_w030_125": e4((0.30, 1.25), cover=True), "frozen_w0_06": e4((0.0, 0.6)), "cover_w0_06": e4((0.0, 0.6), cover=True)}
print(json.dumps({k: {"units": v["units"], "diff": {a: round(b, 3) for a, b in v["diff"].items()}, "rel": {a: round(b, 3) for a, b in v["rel"].items() if a in ("mean", "lo", "hi")}} for k, v in E4.items()}, indent=0), flush=True)

# ------------------------------------------------------------------ same-trial benchmark with the coverage rule
def same_trial_cov(win, cover):
    rows = []
    for s in coh:
        t, u, spikes = load_session(s)
        isL = ((t.status == "L") & t.performed & t.active).values; isN = ((t.status == "N") & t.performed & t.active).values
        X = counts(spikes, t.pole_out_time.values, win[0], win[1]) / (win[1] - win[0])
        if cover: X[~obs_mask(t, t.pole_out_time.values, win[0], win[1])] = np.nan
        for j in range(len(spikes)):
            if u.cell_type.values[j] != "Wide width spiking": continue
            xl, xn = X[isL, j], X[isN, j]; xl, xn = xl[np.isfinite(xl)], xn[np.isfinite(xn)]
            if len(xl) < 5 or len(xn) < 5: continue
            rows.append(dict(subject_id=t.subject_id.iloc[0], rate_L=xl.mean(), rate_N=xn.mean()))
    U = pd.DataFrame(rows)
    return dict(units=int(len(U)), ratio=float(U.rate_L.mean() / U.rate_N.mean()), n_lower=int((U.rate_L < U.rate_N).sum()),
                animal_ratio=tci(U.groupby("subject_id").apply(lambda g: g.rate_L.mean() / g.rate_N.mean(), include_groups=False).values))
BM = {"frozen": same_trial_cov(W_SAME_TRIAL, False), "cover": same_trial_cov(W_SAME_TRIAL, True)}
print("benchmark", json.dumps(BM, default=float), flush=True)

LAB = {a: f"A{i+1}" for i, a in enumerate(sorted(load_status().subject_id.unique().tolist()))}   # same labelling as p5i_figures.py (sorted subject ids)
cov_json = {}
for _, r in covs.iterrows():
    cov_json.setdefault(r.window, {}).setdefault(r.set, {})[r.response.replace(" ", "_")] = dict(n=int(r.n), n_unobserved=int(r.n_unobserved))
boot_json = {}
for (lab, blk), g in BT.groupby(["label", "block"]):
    d = dict(iv_mean=float(g.iv_mean.iloc[0]), iv_se=float(g.iv_se.iloc[0]))
    for _, r in g.iterrows():
        d[LAB.get(r.subject_id, r.subject_id)] = dict(delta=float(r.delta), lo=float(r.boot_lo), hi=float(r.boot_hi))
    boot_json.setdefault(lab, {})[f"b{blk}"] = d
outcome_json = {r["target_set"]: {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in r.items() if k != "target_set"} for r in rq}
json.dump(dict(coverage=cov_json, bootstrap=boot_json, outcome_restricted=outcome_json, variants=results, same_rows_S13=same_rows, bootstrap_span_scored_targets=boot_span, excluded_sessions_reenter=dict(sessions=excl, draws_with_valid_contrast=int(reenter), n_draws=nb),
               E4=E4, benchmark_cover=BM, obs_horizon_s=OBS_HORIZON, support_vs_frozen=support), open(os.path.join(OUT, "respecified_summary.json"), "w"), indent=1, default=float)
print(f"done in {time.time()-t0:.0f}s")
