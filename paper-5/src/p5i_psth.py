"""Time-resolved descriptive curves for Figures 2 and 4 (same-trial L vs N; next-trial PL - PN). Run: python -I src/p5i_psth.py"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *
OUT = os.path.join(HERE, "..", "results", "benchmark"); PR = os.path.join(HERE, "..", "results", "pairs")
coh = load_status().session.unique().tolist()
edges = np.arange(-0.3, 1.3001, 0.05)
same, nxt = [], []
for s in coh:
    t, u, spikes = load_session(s)
    isL = ((t.status == "L") & t.performed & t.active).values; isN = ((t.status == "N") & t.performed & t.active).values
    cls = history_class(t, "twoback").values; ins = t.instr.values
    perfN = isN
    X1 = counts(spikes, t.pole_out_time.values, *W_PRIMARY) / (W_PRIMARY[1] - W_PRIMARY[0]); rate = np.nanmean(X1[perfN], axis=0)
    wide = u.cell_type.values == "Wide width spiking"
    qual = wide & (rate >= MIN_RATE) & (wide.sum() >= 0)
    B = np.stack([counts(spikes, t.pole_out_time.values, edges[k], edges[k + 1]) / (edges[k + 1] - edges[k]) for k in range(len(edges) - 1)], axis=2)  # trials x units x bins
    for j in np.where(wide)[0]:
        xl = B[isL][:, j, :]; xn = B[isN][:, j, :]
        if len(xl) >= 5 and len(xn) >= 5:
            same.append(dict(subject_id=t.subject_id.iloc[0], session=s, unit=j, L=np.nanmean(xl, 0), N=np.nanmean(xn, 0)))
    if qual.sum() >= MIN_UNITS:
        for j in np.where(qual)[0]:
            ok = True; m = {}
            for c in ("PL", "PN"):
                v = []
                for i_ in ("R", "L"):
                    sel = (cls == c) & (ins == i_)
                    if sel.sum() < MIN_CELL: ok = False; break
                    v.append(np.nanmean(B[sel][:, j, :], 0))
                if not ok: break
                m[c] = np.mean(v, 0)
            if ok: nxt.append(dict(subject_id=t.subject_id.iloc[0], session=s, unit=j, PL=m["PL"], PN=m["PN"]))
centers = 0.5 * (edges[:-1] + edges[1:])
def anim(rows, a, b):
    df = pd.DataFrame({"subject_id": [r["subject_id"] for r in rows]})
    A = {}
    for sid in sorted(df.subject_id.unique()):
        rr = [r for r in rows if r["subject_id"] == sid]
        A[sid] = (np.mean([r[a] for r in rr], 0), np.mean([r[b] for r in rr], 0), len(rr))
    return A
A = anim(same, "L", "N")
ratio = np.array([A[k][0] / A[k][1] for k in A]); 
dsame = pd.DataFrame({"t": centers, "ratio_mean": ratio.mean(0), "ratio_se": ratio.std(0, ddof=1) / np.sqrt(len(A)),
                      "rateL": np.mean([A[k][0] for k in A], 0), "rateN": np.mean([A[k][1] for k in A], 0)})
for k, sid in enumerate(A): dsame[f"ratio_{sid}"] = ratio[k]
dsame.to_csv(os.path.join(OUT, "same_trial_timecourse.tsv"), sep="\t", index=False)
A2 = anim(nxt, "PL", "PN"); diff = np.array([A2[k][0] - A2[k][1] for k in A2]); n = len(A2); tq = stats.t.ppf(0.975, n - 1)
dn = pd.DataFrame({"t": centers, "diff_mean": diff.mean(0), "diff_lo": diff.mean(0) - tq * diff.std(0, ddof=1) / np.sqrt(n), "diff_hi": diff.mean(0) + tq * diff.std(0, ddof=1) / np.sqrt(n),
                   "rate_PN": np.mean([A2[k][1] for k in A2], 0)})
for k, sid in enumerate(A2): dn[f"diff_{sid}"] = diff[k]
dn.to_csv(os.path.join(PR, "next_trial_timecourse.tsv"), sep="\t", index=False)
print("same-trial ratio by bin (animal mean):", dict(zip(np.round(centers[::4], 2), np.round(dsame.ratio_mean.values[::4], 2))))
print("next-trial diff by bin (animal mean):", dict(zip(np.round(centers[::4], 2), np.round(dn.diff_mean.values[::4], 2))))
print("units same", len(same), "units next", len(nxt), "animals", len(A), len(A2))
# exact sign-flip p for E4 and E5
cs = json.load(open(os.path.join(PR, "checks_summary.json")))
def sf(vals):
    v = np.array(list(vals), float); n = len(v); sg = np.array(np.meshgrid(*[[-1, 1]] * n)).reshape(n, -1).T
    return float(np.mean(np.abs((sg * v).mean(1)) >= abs(v.mean()) - 1e-12))
res = {k: sf(cs["E4"][k]["each"].values()) for k in cs["E4"]}
res.update({f"E5_{m}": sf(cs["E5"][m]["each"].values()) for m in cs["E5"]})
json.dump(res, open(os.path.join(PR, "signflip_p_E4_E5.json"), "w"), indent=1); print("sign-flip p:", {k: round(v, 4) for k, v in res.items()})
