"""Stage A (history-blind): held-out coding scores for the primary specification; readout stability (AUC), intact separation, noise floor.
The scores file carries NO history class. Run: python -I src/p5i_stageA.py"""
import os, sys, json, time
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *

OUT = os.path.join(HERE, "..", "results", "endpoint"); os.makedirs(OUT, exist_ok=True)
files = pd.read_csv(os.path.join(HERE, "..", "results", "inventory", "files.tsv"), sep="\t")
t0 = time.time()
spec = dict(window=W_PRIMARY, units="wide_rate1", train="ref", target="all", hist="twoback", K=K_BLOCKS, shrink=True)
coh = load_status().session.unique().tolist()
S, D = [], []
for s in coh:
    sc, dg = score_session(s, spec)
    D.append(dg)
    if sc is not None and len(sc): S.append(sc)
S = pd.concat(S, ignore_index=True)
S.drop(columns=["session_class_key"], errors="ignore").to_csv(os.path.join(OUT, "scores_primary_blind.tsv.gz"), sep="\t", index=False)
pd.DataFrame(D).to_csv(os.path.join(OUT, "stageA_session_diagnostics.tsv"), sep="\t", index=False)
dg = pd.DataFrame(D)
print("sessions:", len(coh), "scored:", S.session.nunique(), "targets:", len(S), "animals:", S.subject_id.nunique(), f"({time.time()-t0:.0f}s)")
print(dg.status.value_counts().to_dict(), "folds ok/skipped:", int(dg.folds_ok.sum()), int(dg.folds_skipped.sum()))

# (i) intact separation (history blind): instruction R minus L, scaled and raw, per session then animal (equal session weights by n)
def sep(g, col):
    return g[g.instr == "R"][col].mean() - g[g.instr == "L"][col].mean()
rows = []
for a, g in S.groupby("subject_id"):
    ss = [(sep(h, "s_scaled"), len(h)) for _, h in g.groupby("session") if (h.instr == "R").sum() >= 5 and (h.instr == "L").sum() >= 5]
    if not ss: continue
    v = np.array([x for x, _ in ss]); w = np.array([n for _, n in ss], float)
    # AUC of scaled score for instruction, pooled over the animal's targets
    yy = (g.instr == "R").values.astype(int); sc = g.s_scaled.values
    r = stats.rankdata(sc); auc = (r[yy == 1].sum() - (yy == 1).sum() * ((yy == 1).sum() + 1) / 2) / ((yy == 1).sum() * (yy == 0).sum())
    rows.append(dict(subject_id=a, sessions=len(ss), n_targets=len(g), D_intact=float(np.average(v, weights=w)), auc=float(auc)))
A = pd.DataFrame(rows)
A.to_csv(os.path.join(OUT, "stageA_animal_readout.tsv"), sep="\t", index=False)
print(A.round(3).to_string())
print("mean D_intact", A.D_intact.mean().round(3), "min", A.D_intact.min().round(3), "| mean AUC", A.auc.mean().round(3), "animals AUC>=0.55:", int((A.auc >= 0.55).sum()))

# (ii) noise floor with random labels (history blind): prevalence 0.35, blocks of PERM_BLOCK targets, 500 draws
rng = np.random.default_rng(SEED)
q = 0.35
S = S.sort_values(["session", "pos"]).reset_index(drop=True)
cohort_means, animal_sd = [], {a: [] for a in S.subject_id.unique()}
idx_by_sess = {s: g.index.values for s, g in S.groupby("session")}
for d in range(500):
    lab = np.array([""] * len(S), dtype=object)
    for s, ix in idx_by_sess.items():
        for k in range(0, len(ix), PERM_BLOCK):
            blk = ix[k:k + PERM_BLOCK]
            npl = int(round(q * len(blk)))
            sel = rng.choice(len(blk), npl, replace=False)
            lab[blk] = "PN"; lab[blk[sel]] = "PL"
    S["hist_class"] = lab
    _, At = animal_table(S, "s_scaled")
    if len(At) < 5: continue
    cohort_means.append(At.delta.mean())
    for a, v in zip(At.subject_id, At.delta): animal_sd[a].append(v)
cm = np.array(cohort_means)
floor = dict(n_draws=int(len(cm)), cohort_mean_sd=float(cm.std(ddof=1)), cohort_mean_abs95=float(np.quantile(np.abs(cm), 0.95)),
             animal_delta_sd={a: float(np.std(v, ddof=1)) for a, v in animal_sd.items() if len(v) > 5})
print("noise floor (random labels, prevalence 0.35): SD of cohort mean", round(floor["cohort_mean_sd"], 4), "| 95% of |mean| <", round(floor["cohort_mean_abs95"], 4))
print("per-animal SD of delta under random labels:", {a: round(v, 3) for a, v in floor["animal_delta_sd"].items()})
summ = dict(sessions_total=len(coh), sessions_scored=int(S.session.nunique()), targets=int(len(S)), animals=int(S.subject_id.nunique()),
            folds_ok=int(dg.folds_ok.sum()), folds_skipped=int(dg.folds_skipped.sum()),
            D_intact_mean=float(A.D_intact.mean()), D_intact_min=float(A.D_intact.min()), auc_mean=float(A.auc.mean()), animals_auc_ge_055=int((A.auc >= 0.55).sum()),
            noise_floor=floor)
json.dump(summ, open(os.path.join(OUT, "stageA_summary.json"), "w"), indent=1)
