import sys, os; sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from p5i_pipeline import *
coh = load_status().session.unique().tolist()
rows=[]
for s in coh:
    t, u, spikes = load_session(s)
    perfN = ((t.status=="N") & t.performed & t.active).values
    X1 = counts(spikes, t.pole_out_time.values, *W_PRIMARY)/(W_PRIMARY[1]-W_PRIMARY[0])
    rate = np.nanmean(X1[perfN], axis=0)
    um = (u.cell_type.values=="Wide width spiking") & (rate>=MIN_RATE)
    if um.sum()<3: continue
    X=X1[:,um]; ins=t.instr.values; resp=t.response.values
    m = perfN & np.isin(resp, ["correct","incorrect"])
    choice = np.where(resp=="correct", ins, np.where(ins=="R","L","R"))
    for lab, yy in [("instruction", (ins=="R")), ("choice", (choice=="R"))]:
        y = yy[m].astype(int)
        if (y==1).sum()<10 or (y==0).sum()<10: continue
        pv = np.array([stats.ttest_ind(X[m][y==1][:,j], X[m][y==0][:,j], equal_var=False).pvalue for j in range(X.shape[1])])
        d = np.abs((X[m][y==1].mean(0)-X[m][y==0].mean(0))/np.sqrt(0.5*(X[m][y==1].var(0,ddof=1)+X[m][y==0].var(0,ddof=1))+1e-9))
        rows.append(dict(label=lab, frac_sig=(pv<0.05).mean(), dprime=d.mean(), n=len(pv)))
d=pd.DataFrame(rows); print(d.groupby("label").agg(sessions=("n","count"), units=("n","sum"), frac_sig=("frac_sig","mean"), dprime=("dprime","mean")).round(3).to_string())
