"""Coding-direction pipeline (protocol v1, sections 5, 6, 8, 9). Pure functions; no I/O except loading session spike data.
Stage separation: score_session() never sees the history class of a target; the class is attached afterwards (join_history)."""
import os, sys, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, h5py
import p5i_io as io
from p5i_config import *
from scipy import stats

ROOT = os.path.join(HERE, "..")
TS = None

def load_status():
    global TS
    if TS is None:
        TS = pd.read_csv(os.path.join(ROOT, "results", "pairs", "trials_status.tsv.gz"), sep="\t", low_memory=False)
    return TS

_cache = {}
def load_session(sess):
    """trials (status table rows of the session) and units (cell_type, sorted spikes)."""
    if sess in _cache: return _cache[sess]
    t = load_status(); t = t[t.session == sess].sort_values("pos").reset_index(drop=True)
    fn = [x for x in io.list_files() if sess in x][0]
    with h5py.File(fn, "r") as f:
        u, spikes, wf = io.read_units(f)
    spikes = [np.sort(s) for s in spikes]
    _cache[sess] = (t, u, spikes)
    return _cache[sess]

def counts(spikes, anchors, a, b):
    """spike counts in [anchor+a, anchor+b) for each unit (rows) x anchor (columns) -> (n_trials, n_units)"""
    out = np.full((len(anchors), len(spikes)), np.nan)
    ok = np.isfinite(anchors)
    for j, s in enumerate(spikes):
        lo = np.searchsorted(s, anchors[ok] + a, side="left"); hi = np.searchsorted(s, anchors[ok] + b, side="left")
        out[ok, j] = hi - lo
    return out

def obs_mask(t, anchors, a, b, horizon=None):
    """True for rows whose window [anchor+a, anchor+b) lies inside [start_time, start_time + horizon] of that trial, where the horizon (OBS_HORIZON by default) is an empirical cutoff and not a recorded observation interval.
    Empirical rule: in the 40 cohort files the last stored spike of the trials with at least 200 spikes lies 4.99-5.49 s after the trial start (1st percentile 5.26 s); the files carry no per-trial or per-unit observation interval, so
    OBS_HORIZON is a conservative cutoff chosen once from the pooled record. The frozen counter divides the spikes found in a window by its nominal duration, so unrecorded time (whole or part of a window) counts as silence."""
    st = t.start_time.values
    with np.errstate(invalid="ignore"):
        return (anchors + a >= st - 1e-9) & (anchors + b <= st + (OBS_HORIZON if horizon is None else horizon) + 1e-9)

def history_class(t, hist="twoback"):
    """class of each row as target of a (t-2, t-1, t) triple. Re-derives the stage-0 rule for sensitivity variants."""
    consec = (t.id - t.id_m1 == 1) & (t.id_m1 - t.id_m2 == 1)
    base = (t.status == "N") & t.performed & t.active & t.act_m1.fillna(False).astype(bool) & t.act_m2.fillna(False).astype(bool) & \
           t.perf_m1.fillna(False).astype(bool) & t.perf_m2.fillna(False).astype(bool) & consec & (t.d1 <= MAX_START_TO_START) & (t.d2 <= MAX_START_TO_START)
    cls = pd.Series("", index=t.index)
    if hist == "twoback":
        cls[base & (t.status_m2 == "N") & (t.status_m1 == "L")] = "PL"
        cls[base & (t.status_m2 == "N") & (t.status_m1 == "N")] = "PN"
    elif hist == "oneback":
        cls[base & (t.status_m1 == "L") & (t.status_m2 != "O")] = "PL"
        cls[base & (t.status_m1 == "N") & (t.status_m2 != "O")] = "PN"
    return cls

def shrunk_axis(Z, y, shrink=True):
    """Z: (n, p) z-scored rates; y: 1 for instruction R, 0 for L. returns unit-norm axis or None."""
    R, L = Z[y == 1], Z[y == 0]
    d = R.mean(0) - L.mean(0)
    if shrink:
        se = np.sqrt(R.var(0, ddof=1) / len(R) + L.var(0, ddof=1) / len(L))
        tt = np.where(se > 0, d / np.where(se > 0, se, 1), 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where(np.abs(tt) > 1, 1 - 1 / np.where(np.abs(tt) > 1, tt, 2.0) ** 2, 0.0)
        w = d * np.maximum(f, 0)
    else:
        w = d
    n = np.linalg.norm(w)
    return None if n < 1e-12 else w / n

def score_session(sess, spec, noise=False):
    """Held-out instruction-coding scores for the targets of one session. spec keys:
    window (a,b) rel pole_out [or nc window rel pole_in when nc=True], units ('wide_rate1','wide_all','all_rate1'), train ('ref','allN','ref_correct'),
    target ('all','correct','no_early'), hist ('twoback','oneback'), K, shrink (bool), min_units.
    Returns DataFrame of scored target rows (no history class in the output) and a diagnostics dict."""
    t, u, spikes = load_session(sess)
    nc = spec.get("nc", False)
    cover = spec.get("cover", False)            # re-specification: windows not fully inside the stored spike interval are missing, not zero
    screen = spec.get("screen", "session")      # "session" = frozen rule (session-wide rate, uses held-out trials); "train" = rate screen inside each training partition
    ukind = spec.get("units", "wide_rate1")
    ctype = u.cell_type.values
    if screen == "train":
        um = {"wide_rate1": (ctype == "Wide width spiking"), "wide_all": (ctype == "Wide width spiking"), "all_rate1": np.ones(len(ctype), bool)}[ukind]
    else:
        # unit rule (condition-blind, primary window)
        perfN = (t.status == "N") & t.performed & t.active
        X1 = counts(spikes, t.pole_out_time.values, W_PRIMARY[0], W_PRIMARY[1]) / (W_PRIMARY[1] - W_PRIMARY[0])
        if cover: X1[~obs_mask(t, t.pole_out_time.values, W_PRIMARY[0], W_PRIMARY[1], spec.get("horizon"))] = np.nan
        rate = np.nanmean(X1[perfN.values], axis=0)
        um = {"wide_rate1": (ctype == "Wide width spiking") & (rate >= MIN_RATE), "wide_all": (ctype == "Wide width spiking"),
              "all_rate1": (rate >= MIN_RATE)}[ukind]
    rate_screen = (screen == "train") and ukind in ("wide_rate1", "all_rate1")
    if um.sum() < spec.get("min_units", MIN_UNITS):
        return None, dict(session=sess, status="too_few_units", n_units=int(um.sum()))
    sp = [spikes[i] for i in np.where(um)[0]]
    if nc:
        X = counts(sp, t.pole_in_time.values, W_NC_REL_POLE_IN[0], W_NC_REL_POLE_IN[1]) / (W_NC_REL_POLE_IN[1] - W_NC_REL_POLE_IN[0])
        if cover: X[~obs_mask(t, t.pole_in_time.values, W_NC_REL_POLE_IN[0], W_NC_REL_POLE_IN[1], spec.get("horizon"))] = np.nan
    else:
        a, b = spec.get("window", W_PRIMARY)
        X = counts(sp, t.pole_out_time.values, a, b) / (b - a)
        if cover: X[~obs_mask(t, t.pole_out_time.values, a, b, spec.get("horizon"))] = np.nan
    cls = history_class(t, spec.get("hist", "twoback"))
    pos = t.pos.values
    act = t.active.values
    first, last = pos[act].min(), pos[act].max()
    K = spec.get("K", K_BLOCKS)
    edges = np.linspace(first, last + 1, K + 1)
    block = np.clip(np.searchsorted(edges, pos, side="right") - 1, 0, K - 1)
    instr = t.instr.values
    y_all = np.where(instr == "R", 1, np.where(instr == "L", 0, -1))
    resp = t.response.values
    prevN_perf = (t.status_m1 == "N").values & t.perf_m1.fillna(False).astype(bool).values
    if nc:
        trainable = t.performed.values & t.active.values & np.isin(t.status.values, ["N", "L"])
    else:
        tr = spec.get("train", "ref")
        trainable = ((t.status == "N") & t.performed & t.active).values
        if tr in ("ref", "ref_correct"): trainable = trainable & prevN_perf
        if tr == "ref_correct": trainable = trainable & (resp == "correct")
    # target definition
    tgt = (cls != "").values
    tk = spec.get("target", "all")
    if tk == "correct": tgt = tgt & (resp == "correct")
    if tk == "no_early": tgt = tgt & (resp != "early lick")
    rows = []
    diag = dict(session=sess, status="ok", n_units=int(um.sum()), folds_ok=0, folds_skipped=0)
    if nc:
        # score trial t-1 of each valid target: row index of t-1 is i-1 (consecutive pos)
        idx_t = np.where(tgt)[0]
        test_rows_by_block = {}
        for i in idx_t:
            j = i - 1
            if j < 0 or block[j] != block[i] or (i - 2 < 0) or block[i - 2] != block[i]: continue
            test_rows_by_block.setdefault(block[i], []).append((i, j))
    else:
        idx_t = np.where(tgt)[0]
        test_rows_by_block = {}
        for i in idx_t:
            if i - 2 < 0 or block[i - 1] != block[i] or block[i - 2] != block[i]: continue
            test_rows_by_block.setdefault(block[i], []).append((i, i))
    for b in range(K):
        pairs = test_rows_by_block.get(b, [])
        if not pairs: diag["folds_skipped"] += 1; continue
        pb = pos[block == b]; lo, hi = pb.min(), pb.max()
        train = trainable & (block != b) & ((pos < lo - PURGE) | (pos > hi + PURGE)) & (y_all >= 0) & np.all(np.isfinite(X), axis=1)
        ytr = y_all[train]
        if (ytr == 1).sum() < MIN_TRAIN_PER_INSTR or (ytr == 0).sum() < MIN_TRAIN_PER_INSTR:
            diag["folds_skipped"] += 1; continue
        mu = X[train].mean(0); sd = X[train].std(0, ddof=1); keep = sd > 0
        if rate_screen: keep = keep & (mu >= MIN_RATE)      # screen on the training partition only
        if keep.sum() < (spec.get("min_units", MIN_UNITS) if screen == "train" else 1): diag["folds_skipped"] += 1; continue
        Ztr = (X[train][:, keep] - mu[keep]) / sd[keep]
        w = shrunk_axis(Ztr, ytr, spec.get("shrink", True))
        if w is None: diag["folds_skipped"] += 1; continue
        s_tr = Ztr @ w
        ss = ((s_tr[ytr == 1] - s_tr[ytr == 1].mean()) ** 2).sum() + ((s_tr[ytr == 0] - s_tr[ytr == 0].mean()) ** 2).sum()
        sd_train = np.sqrt(ss / (len(s_tr) - 2))
        if sd_train < 1e-9: diag["folds_skipped"] += 1; continue
        diag["folds_ok"] += 1
        for (i, j) in pairs:
            xi = X[j]
            if not np.all(np.isfinite(xi)): continue
            s = float(((xi[keep] - mu[keep]) / sd[keep]) @ w)
            lab = instr[j]
            if lab not in ("R", "L"): continue
            rows.append(dict(session=sess, subject_id=t.subject_id.iloc[i], pos=int(pos[i]), block=int(b), instr=lab, s_raw=s, s_scaled=s / sd_train,
                             sd_train=sd_train, n_train=int(train.sum()), n_units=int(keep.sum())))
    out = pd.DataFrame(rows)
    if len(out): out["session_class_key"] = [f"{sess}|{p}" for p in out.pos]
    return out, diag

def join_history(scores, spec):
    """attach history class (stage B only)."""
    t = load_status()
    cl = []
    for sess, g in scores.groupby("session"):
        tt = t[t.session == sess].sort_values("pos").reset_index(drop=True)
        c = history_class(tt, spec.get("hist", "twoback"))
        m = dict(zip(tt.pos.values, c.values))
        cl.append(pd.Series([m[p] for p in g.pos], index=g.index))
    scores = scores.copy(); scores["hist_class"] = pd.concat(cl)
    return scores

def session_contrast(g, col):
    """g: scored targets of one session with hist_class; returns D_PL, D_PN, delta, offset diff, n_eff or None"""
    cells = {}
    for c in ("PL", "PN"):
        for ins in ("R", "L"):
            v = g[(g.hist_class == c) & (g.instr == ins)][col].values
            cells[(c, ins)] = v
    if any(len(v) < MIN_CELL for v in cells.values()): return None
    m = {k: v.mean() for k, v in cells.items()}
    D = {c: m[(c, "R")] - m[(c, "L")] for c in ("PL", "PN")}
    O = {c: 0.5 * (m[(c, "R")] + m[(c, "L")]) for c in ("PL", "PN")}
    n = {k: len(v) for k, v in cells.items()}
    neff = 1.0 / sum(1.0 / v for v in n.values())
    return dict(D_PL=D["PL"], D_PN=D["PN"], delta=D["PL"] - D["PN"], off_PL=O["PL"], off_PN=O["PN"], off_diff=O["PL"] - O["PN"], neff=neff,
                n_PL=n[("PL", "R")] + n[("PL", "L")], n_PN=n[("PN", "R")] + n[("PN", "L")])

def animal_table(scores, col="s_scaled", weights="neff"):
    rows = []
    for sess, g in scores.groupby("session"):
        r = session_contrast(g, col)
        if r is None: continue
        r.update(session=sess, subject_id=g.subject_id.iloc[0]); rows.append(r)
    S = pd.DataFrame(rows)
    if S.empty: return S, pd.DataFrame()
    A = []
    for a, g in S.groupby("subject_id"):
        w = g.neff.values
        A.append(dict(subject_id=a, sessions=len(g), n_PL=int(g.n_PL.sum()), n_PN=int(g.n_PN.sum()),
                      delta=float(np.average(g.delta, weights=w)), D_PL=float(np.average(g.D_PL, weights=w)), D_PN=float(np.average(g.D_PN, weights=w)),
                      off_diff=float(np.average(g.off_diff, weights=w)), neff=float(w.sum())))
    return S, pd.DataFrame(A)

def cohort_summary(vals, margin=MARGIN):
    v = np.asarray(vals, float); n = len(v)
    m = v.mean(); se = v.std(ddof=1) / np.sqrt(n)
    t95 = stats.t.ppf(0.975, n - 1); t90 = stats.t.ppf(0.95, n - 1)
    ci95 = (m - t95 * se, m + t95 * se); ci90 = (m - t90 * se, m + t90 * se)
    # exact sign-flip
    signs = np.array(np.meshgrid(*[[-1, 1]] * n)).reshape(n, -1).T
    means = (signs * v).mean(1)
    p = float(np.mean(np.abs(means) >= abs(m) - 1e-12))
    return dict(n=n, mean=float(m), sd=float(v.std(ddof=1)), se=float(se), ci95_lo=float(ci95[0]), ci95_hi=float(ci95[1]), ci90_lo=float(ci90[0]), ci90_hi=float(ci90[1]),
                p_signflip=p, equivalent=bool(ci90[0] > -margin and ci90[1] < margin), min=float(v.min()), max=float(v.max()), median=float(np.median(v)))
