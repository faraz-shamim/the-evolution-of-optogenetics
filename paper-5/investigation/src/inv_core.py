"""Core of the exploratory measurement investigation (plan: investigation/EXPLORATORY_PLAN.md, frozen before execution).
Decoders D0 (existing shrinkage-scaled projection), D1 (L2 logistic regression, nested blocked tuning) and D2 (shrinkage LDA), the temporally blocked
cross-validation of protocol v1 (K = 5 contiguous blocks, purge 2, reference-class training), coverage-aware windows and training-only unit screening.
Nothing here reads a held-out trial before its score is computed: normalisation, unit screening, shrinkage and hyperparameters use training trials only."""
import os, sys, zlib, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
P5 = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(P5, "src"))
os.environ.setdefault("P5I_RAW", os.path.abspath(os.path.join(P5, "..", "paper05_precision_causality", "data", "raw", "DANDI_000009_v0.220126.1903")))
import numpy as np, pandas as pd, h5py
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.metrics import log_loss
import p5i_io as io
from p5i_config import K_BLOCKS, PURGE, MIN_TRAIN_PER_INSTR, MIN_RATE, MIN_UNITS, OBS_HORIZON
import p5i_pipeline as pp
from p5i_pipeline import counts, obs_mask, history_class, shrunk_axis, load_status

SEED2 = 20261217
LR_GRID = (0.01, 0.1, 1.0, 10.0)
INNER_K = 4
DECODERS = ("D0", "D1", "D2")
WINDOWS = {
    "SMP1": ("pole_in_time", 0.0, 0.4), "SMP2": ("pole_in_time", 0.4, 0.8), "SMP3": ("pole_in_time", 0.8, 1.2),
    "DLY1": ("pole_out_time", 0.0, 0.4), "DLY2": ("pole_out_time", 0.4, 0.8), "DLY3": ("pole_out_time", 0.8, 1.2),
    "W1": ("pole_out_time", 0.65, 1.25), "SMP_ALL": ("pole_in_time", 0.0, 1.2), "DLY_ALL": ("pole_out_time", 0.0, 1.2),
}
WINDOW_ORDER = ["SMP1", "SMP2", "SMP3", "SMP_ALL", "DLY1", "DLY2", "DLY3", "DLY_ALL", "W1"]

def seed_seq(*parts):
    return np.random.SeedSequence([SEED2] + [zlib.crc32(p.encode()) if isinstance(p, str) else int(p) for p in parts])

# ---------------------------------------------------------------- sessions
_alm_cache = {}
def thalamic_sessions():
    return load_status().session.unique().tolist()

def load_thalamic(sess):
    return pp.load_session(sess)

def build_status_alm(tr):
    """Status table for an ALM session with the columns that history_class() and the folds use (same rules as src/p5i_pairs.py;
    any light row is status L; no configuration is separated because only the previous-no-light class is used)."""
    t = tr.sort_values("pos").reset_index(drop=True).copy()
    t["status"] = np.where(t.stim_present == 0, "N", "L")
    t["performed"] = (t.is_good == 1) & t.type.isin(["lick left", "lick right"]) & np.isfinite(t.pole_out_time)
    fp, lp = t.pos[t.performed].min(), t.pos[t.performed].max()
    t["active"] = (t.pos >= fp) & (t.pos <= lp)
    t["instr"] = np.where(t.type == "lick right", "R", np.where(t.type == "lick left", "L", ""))
    for k in (1, 2):
        t[f"status_m{k}"] = t.status.shift(k); t[f"perf_m{k}"] = t.performed.shift(k); t[f"act_m{k}"] = t.active.shift(k)
        t[f"id_m{k}"] = t.id.shift(k); t[f"start_m{k}"] = t.start_time.shift(k)
    t["d1"] = t.start_time - t.start_m1; t["d2"] = t.start_m1 - t.start_m2
    return t

def alm_sessions():
    f = pd.read_csv(os.path.join(P5, "results", "inventory", "files.tsv"), sep="\t")
    return f[(f.rec_region == "ALM") & (f.rec_hemisphere == "left") & (f.genotype == "Ai32 x PV-Cre")].session.tolist()

def load_alm(sess):
    if sess in _alm_cache: return _alm_cache[sess]
    if "_trials" not in _alm_cache:
        _alm_cache["_trials"] = pd.read_csv(os.path.join(P5, "results", "inventory", "trials_long.tsv.gz"), sep="\t", low_memory=False)
    t = build_status_alm(_alm_cache["_trials"].query("session == @sess"))
    fn = [x for x in io.list_files() if sess in x][0]
    with h5py.File(fn, "r") as f:
        u, spikes, wf = io.read_units(f)
    _alm_cache[sess] = (t, u, [np.sort(s) for s in spikes])
    return _alm_cache[sess]

# ---------------------------------------------------------------- statistics
def auc(y, s):
    y = np.asarray(y).astype(int); s = np.asarray(s, float)
    n1, n0 = (y == 1).sum(), (y == 0).sum()
    if n1 == 0 or n0 == 0: return np.nan
    r = stats.rankdata(s)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))

def cohort_stats(v, null=0.0):
    """Animal-level summary: mean, t-interval (df = n-1), exact sign-flip p against `null`, leave-one-animal-out range."""
    v = np.asarray(v, float); v = v[np.isfinite(v)]; n = len(v)
    if n < 2: return dict(n=n, mean=float(v.mean()) if n else np.nan)
    m = v.mean(); se = v.std(ddof=1) / np.sqrt(n); t95 = stats.t.ppf(0.975, n - 1)
    d = v - null
    signs = np.array(np.meshgrid(*[[-1, 1]] * n)).reshape(n, -1).T
    p = float(np.mean(np.abs((signs * d).mean(1)) >= abs(d.mean()) - 1e-12))
    loo = [np.delete(v, i).mean() for i in range(n)]
    return dict(n=n, mean=float(m), sd=float(v.std(ddof=1)), se=float(se), lo=float(m - t95 * se), hi=float(m + t95 * se), p_signflip=p,
                min=float(v.min()), max=float(v.max()), loo_min=float(min(loo)), loo_max=float(max(loo)))

# ---------------------------------------------------------------- decoders
def _pooled_sd(s, y):
    ss = ((s[y == 1] - s[y == 1].mean()) ** 2).sum() + ((s[y == 0] - s[y == 0].mean()) ** 2).sum()
    return float(np.sqrt(ss / (len(s) - 2)))

def fit_d0(Z, y, raw=None, pos=None, ctx=None):
    w = shrunk_axis(Z, y, True)
    if w is None: return None, {}
    return (lambda Zn: Zn @ w), {}

def fit_d2(Z, y, raw=None, pos=None, ctx=None):
    m = LinearDiscriminantAnalysis(solver="lsqr", shrinkage="auto", priors=[0.5, 0.5]).fit(Z, y)
    return (lambda Zn: m.decision_function(Zn)), {}

def inner_features(raw_all, tr, ctx, ii):
    """Unit screen and, for a population-size draw, the unit draw of one inner training split, computed from the inner training rows only.
    raw_all: rates of ALL wide-spiking units on the outer training trials; tr: boolean mask of the inner training rows; ii: inner split index.
    Returns (columns, mean, sd) or None when the split cannot supply the units (fewer than MIN_UNITS, or fewer than the requested population size)."""
    mu = raw_all[tr].mean(0); sd = raw_all[tr].std(0, ddof=1)
    keep = np.where((sd > 0) & (mu >= MIN_RATE))[0]
    m = ctx.get("subsample")
    if len(keep) < MIN_UNITS or (m is not None and len(keep) < m): return None
    if m is not None:
        keep = np.sort(seed_rng(ctx["sess"], ctx["win"], "inner", m, ctx["rep"], ctx["block"], ii).choice(keep, m, replace=False))
    return keep, mu[keep], sd[keep]

def fit_d1(Z, y, raw, pos, ctx=None):
    """L2 logistic regression. C comes from LR_GRID by nested temporally blocked validation inside the outer training partition: in every inner
    training split the unit screen, the population-size draw and the standardisation are recomputed from that split's training rows only (inner_features).
    The final model is then fitted on the outer training set with the selected C, on the units screened from the outer training rows."""
    order = np.argsort(pos, kind="stable"); n = len(order)
    raw_all = ctx["raw_all"]
    losses = {C: [] for C in LR_GRID}; wts = []
    for ii, ib in enumerate(np.array_split(order, INNER_K)):
        te = np.zeros(n, bool); te[ib] = True
        lo, hi = pos[te].min(), pos[te].max()
        tr = ~te & ((pos < lo - PURGE) | (pos > hi + PURGE))
        if min((y[tr] == 1).sum(), (y[tr] == 0).sum()) < 10 or min((y[te] == 1).sum(), (y[te] == 0).sum()) < 3: continue
        feat = inner_features(raw_all, tr, ctx, ii)
        if feat is None: continue
        cols, mu, sd = feat
        Ztr, Zte = (raw_all[tr][:, cols] - mu) / sd, (raw_all[te][:, cols] - mu) / sd
        for C in LR_GRID:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mdl = LogisticRegression(C=C, class_weight="balanced", max_iter=1000).fit(Ztr, y[tr])
            losses[C].append(log_loss(y[te], np.clip(mdl.predict_proba(Zte)[:, 1], 1e-12, 1 - 1e-12), labels=[0, 1]))
        wts.append(te.sum())
    if wts:
        mean_loss = [np.average(losses[C], weights=wts) for C in LR_GRID]
        best = int(np.argmin(np.round(mean_loss, 12)))        # ties: smaller C (grid ascending)
        C = LR_GRID[best]; nested = len(wts)
    else:
        C, nested = 1.0, 0                                    # no valid inner fold: default C = 1 (logged)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mdl = LogisticRegression(C=C, class_weight="balanced", max_iter=1000).fit(Z, y)
    return (lambda Zn: mdl.decision_function(Zn)), dict(C=C, inner_folds=nested)

FIT = {"D0": fit_d0, "D1": fit_d1, "D2": fit_d2}

# ---------------------------------------------------------------- session decoding
def window_matrix(S, win, cover=True):
    t, u, spikes = S
    anchor, a, b = WINDOWS[win] if isinstance(win, str) else win
    wide = np.where(u.cell_type.values == "Wide width spiking")[0]
    anc = t[anchor].values.astype(float)
    X = counts([spikes[i] for i in wide], anc, a, b) / (b - a)
    if cover: X[~obs_mask(t, anc, a, b)] = np.nan
    return X

def choice_labels(t):
    ins = t.instr.values; resp = t.response.values
    return np.where(resp == "correct", ins, np.where(resp == "incorrect", np.where(ins == "R", "L", np.where(ins == "L", "R", "")), ""))

def decode_session(S, sess, win, decoders=DECODERS, train_label="instr", restrict_resp=False, subsample=None, reps=1, cover=True, only_pn=False):
    """Held-out scaled decoder scores for the targets of one session.
    train_label: 'instr' (pole position) or 'choice' (defined only for correct/incorrect responses).
    restrict_resp: train and test only on trials whose response is correct or incorrect (needed for choice).
    subsample: None or m: in each fold, m units are drawn without replacement from the kept units, `reps` times (replicate index in column rep).
    Returns (DataFrame of predictions, diagnostics dict)."""
    t, u, spikes = S
    X = window_matrix(S, win, cover)
    cls = history_class(t, "twoback")
    pos = t.pos.values; act = t.active.values
    first, last = pos[act].min(), pos[act].max()
    edges = np.linspace(first, last + 1, K_BLOCKS + 1)
    block = np.clip(np.searchsorted(edges, pos, side="right") - 1, 0, K_BLOCKS - 1)
    instr = t.instr.values; resp = t.response.values
    choice = choice_labels(t)
    lab_arr = instr if train_label == "instr" else choice
    y_all = np.where(lab_arr == "R", 1, np.where(lab_arr == "L", 0, -1))
    prevN_perf = (t.status_m1 == "N").values & t.perf_m1.fillna(False).astype(bool).values
    trainable = ((t.status == "N") & t.performed & t.active).values & prevN_perf
    corr_inc = np.isin(resp, ["correct", "incorrect"])
    if restrict_resp: trainable = trainable & corr_inc
    tgt = (cls != "").values
    if only_pn: tgt = tgt & (cls == "PN").values
    if restrict_resp: tgt = tgt & corr_inc
    by_block = {}
    for i in np.where(tgt)[0]:
        if i - 2 < 0 or block[i - 1] != block[i] or block[i - 2] != block[i]: continue
        by_block.setdefault(block[i], []).append(i)
    rows = []; diag = dict(session=sess, window=win, folds_ok=0, folds_skipped=0, kept=[], C=[])
    for b in range(K_BLOCKS):
        idx = by_block.get(b, [])
        if not idx: diag["folds_skipped"] += 1; continue
        pb = pos[block == b]; lo, hi = pb.min(), pb.max()
        train = trainable & (block != b) & ((pos < lo - PURGE) | (pos > hi + PURGE)) & (y_all >= 0) & np.all(np.isfinite(X), axis=1)
        ytr = y_all[train]
        if (ytr == 1).sum() < MIN_TRAIN_PER_INSTR or (ytr == 0).sum() < MIN_TRAIN_PER_INSTR: diag["folds_skipped"] += 1; continue
        mu = X[train].mean(0); sd = X[train].std(0, ddof=1)
        keep = (sd > 0) & (mu >= MIN_RATE)
        if keep.sum() < MIN_UNITS: diag["folds_skipped"] += 1; continue
        kept_idx = np.where(keep)[0]
        diag["folds_ok"] += 1; diag["kept"].append(int(keep.sum()))
        if subsample is not None and keep.sum() < subsample:
            diag["short"] = True; continue                      # session cannot supply this level in this fold
        subsets = [kept_idx] if subsample is None else [seed_rng(sess, win if isinstance(win, str) else "x", subsample, r, b).choice(kept_idx, subsample, replace=False) for r in range(reps)]
        for r, sub in enumerate(subsets):
            Ztr = (X[train][:, sub] - mu[sub]) / sd[sub]
            raw = X[train][:, sub]
            for dname in decoders:
                ctx = dict(raw_all=X[train], sess=sess, win=win if isinstance(win, str) else "x", subsample=subsample, rep=r, block=b)
                fn, info = FIT[dname](Ztr, ytr, raw, pos[train], ctx)
                if fn is None: diag["folds_skipped"] += 1; continue
                s_tr = fn(Ztr); sdt = _pooled_sd(s_tr, ytr)
                if sdt < 1e-9: continue
                if "C" in info: diag["C"].append(info["C"])
                for i in idx:
                    xi = X[i]
                    if not np.all(np.isfinite(xi)): continue
                    if not (instr[i] in ("R", "L")): continue
                    s = float(fn(((xi[sub] - mu[sub]) / sd[sub])[None, :])[0])
                    rows.append((sess, t.subject_id.iloc[i], int(pos[i]), int(b), dname, r, int(len(sub)), instr[i], choice[i], resp[i], cls.iloc[i], s, s / sdt))
    out = pd.DataFrame(rows, columns=["session", "subject_id", "pos", "block", "decoder", "rep", "n_units", "instr", "choice", "response", "hist_class", "s_raw", "score"])
    return out, diag

def seed_rng(*parts):
    return np.random.default_rng(seed_seq(*parts))

def session_auc(df, min_each=5, label="instr"):
    """AUC of the scaled scores for a label ('instr' or 'choice') within one session's predictions of one decoder; NaN if a class has < min_each targets."""
    d = df[df[label].isin(["R", "L"])]
    y = (d[label] == "R").values.astype(int)
    if (y == 1).sum() < min_each or (y == 0).sum() < min_each: return np.nan, len(d)
    return auc(y, d.score.values), len(d)
