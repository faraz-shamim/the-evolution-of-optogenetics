"""History-blind readout diagnostics (exploratory, no history labels used)."""
import sys, os; sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *
coh = load_status().session.unique().tolist()
def auc(y, s):
    r = stats.rankdata(s); n1 = (y==1).sum(); n0 = (y==0).sum()
    return (r[y==1].sum() - n1*(n1+1)/2)/(n1*n0)
rows=[]
for s in coh:
    t, u, spikes = load_session(s)
    perfN = ((t.status=="N") & t.performed & t.active).values
    X1 = counts(spikes, t.pole_out_time.values, *W_PRIMARY)/ (W_PRIMARY[1]-W_PRIMARY[0])
    rate = np.nanmean(X1[perfN], axis=0)
    um = (u.cell_type.values=="Wide width spiking") & (rate>=MIN_RATE)
    if um.sum() < 3: continue
    X = X1[:, um]
    ins = t.instr.values; resp = t.response.values
    for lab, m in [("all", perfN), ("correct", perfN & (resp=="correct")), ("correct+incorrect", perfN & np.isin(resp, ["correct","incorrect"]))]:
        y = (ins[m]=="R").astype(int)
        if (y==1).sum()<10 or (y==0).sum()<10: continue
        pv = np.array([stats.ttest_ind(X[m][y==1][:,j], X[m][y==0][:,j], equal_var=False).pvalue for j in range(X.shape[1])])
        # mean |d'| per unit
        d = np.abs((X[m][y==1].mean(0)-X[m][y==0].mean(0))/np.sqrt(0.5*(X[m][y==1].var(0,ddof=1)+X[m][y==0].var(0,ddof=1))+1e-9))
        rows.append(dict(session=s, subject=t.subject_id.iloc[0], sel=lab, n_units=int(um.sum()), n_trials=int(m.sum()), frac_sig=float((pv<0.05).mean()), mean_abs_dprime=float(d.mean()), mean_rate=float(rate[um].mean())))
d = pd.DataFrame(rows)
print(d.groupby("sel").agg(sessions=("session","count"), units=("n_units","sum"), frac_sig=("frac_sig","mean"), dprime=("mean_abs_dprime","mean"), rate=("mean_rate","mean")).round(3).to_string())
print(d[d.sel=="correct"].groupby("subject").agg(sessions=("session","count"), units=("n_units","sum"), frac_sig=("frac_sig","mean"), dprime=("mean_abs_dprime","mean"), rate=("mean_rate","mean")).round(3).to_string())
# cross-fitted AUC under alternative blind readouts (exploratory)
def run(spec, label):
    S=[]
    for s in coh:
        sc, dg = score_session(s, spec)
        if sc is not None and len(sc): S.append(sc)
    S = pd.concat(S)
    out=[]
    for a,g in S.groupby("subject_id"):
        y=(g.instr=="R").values.astype(int); out.append(auc(y, g.s_scaled.values))
    print(f"{label:38s} animals={len(out)} mean AUC={np.mean(out):.3f} per-animal={np.round(out,2).tolist()}")
base = dict(window=W_PRIMARY, units="wide_rate1", train="ref", target="all", hist="twoback", K=5, shrink=True)
run(base, "primary (frozen)")
run({**base, "train":"ref_correct"}, "train correct only")
run({**base, "target":"correct"}, "targets correct only")
run({**base, "train":"ref_correct", "target":"correct"}, "train+targets correct")
run({**base, "window":(0.3,1.25)}, "window 0.3-1.25")
run({**base, "window":(0.0,1.25)}, "window 0-1.25")
run({**base, "units":"all_rate1"}, "all classes rate>=1")
run({**base, "shrink":False}, "no shrink")
