"""E4 sensitivity (labelled post-freeze, exploratory): (a) block-stratified, (b) per-session mean instead of per-unit mean, (c) leave-one-animal-out. Run: python -I src/p5i_e4_sens.py"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *
PR = os.path.join(HERE, "..", "results", "pairs")
coh = load_status().session.unique().tolist()
rows = []
for s in coh:
    t, u, spikes = load_session(s)
    perfN = ((t.status == "N") & t.performed & t.active).values
    X1 = counts(spikes, t.pole_out_time.values, *W_PRIMARY) / (W_PRIMARY[1] - W_PRIMARY[0]); rate = np.nanmean(X1[perfN], axis=0)
    um = (u.cell_type.values == "Wide width spiking") & (rate >= MIN_RATE)
    if um.sum() < MIN_UNITS: continue
    cls = history_class(t, "twoback").values; ins = t.instr.values; pos = t.pos.values
    act = t.active.values; first, last = pos[act].min(), pos[act].max()
    edges = np.linspace(first, last + 1, K_BLOCKS + 1); blk = np.clip(np.searchsorted(edges, pos, side="right") - 1, 0, K_BLOCKS - 1)
    for k, j in enumerate(np.where(um)[0]):
        x = X1[:, j]; dd = []
        for b in range(K_BLOCKS):
            m = {}
            for c in ("PL", "PN"):
                v = []
                for i_ in ("R", "L"):
                    sel = (cls == c) & (ins == i_) & (blk == b) & np.isfinite(x)
                    if sel.sum() < 2: v = None; break
                    v.append(x[sel].mean())
                if v is None: m = None; break
                m[c] = np.mean(v)
            if m: dd.append(m["PL"] - m["PN"])
        if dd: rows.append(dict(subject_id=t.subject_id.iloc[0], session=s, unit=j, diff=np.mean(dd), nblocks=len(dd)))
U = pd.DataFrame(rows)
A = U.groupby("subject_id")["diff"].mean(); v = A.values; n = len(v); se = v.std(ddof=1) / np.sqrt(n); tq = stats.t.ppf(0.975, n - 1)
sg = np.array(np.meshgrid(*[[-1, 1]] * n)).reshape(n, -1).T; p = float(np.mean(np.abs((sg * v).mean(1)) >= abs(v.mean()) - 1e-12))
res = dict(block_stratified=dict(mean=float(v.mean()), lo=float(v.mean() - tq * se), hi=float(v.mean() + tq * se), p_signflip=p, units=int(len(U)), each={k: float(x) for k, x in A.items()}))
# session-level mean and LOAO from the primary E4 unit table
U0 = pd.read_csv(os.path.join(PR, "E4_units_W1.tsv"), sep="\t")
S = U0.groupby(["subject_id", "session"])["diff"].mean().reset_index(); A2 = S.groupby("subject_id")["diff"].mean(); v2 = A2.values
res["session_mean"] = dict(mean=float(v2.mean()), lo=float(v2.mean() - tq * v2.std(ddof=1) / np.sqrt(n)), hi=float(v2.mean() + tq * v2.std(ddof=1) / np.sqrt(n)))
A0 = U0.groupby("subject_id")["diff"].mean(); lo = {}
for a in A0.index:
    w = A0.drop(a).values; m = len(w); lo[a] = dict(mean=float(w.mean()), lo=float(w.mean() - stats.t.ppf(0.975, m - 1) * w.std(ddof=1) / np.sqrt(m)), hi=float(w.mean() + stats.t.ppf(0.975, m - 1) * w.std(ddof=1) / np.sqrt(m)))
res["loao"] = lo
json.dump(res, open(os.path.join(PR, "E4_sensitivity.json"), "w"), indent=1)
print({k: ({a: round(b, 3) for a, b in v.items() if a in ("mean", "lo", "hi", "p_signflip")} if k != "loao" else {a: round(b["mean"], 3) for a, b in v.items()}) for k, v in res.items()})
