"""Summaries of the decoding analyses (plan sections 2, 3, 6). Reads results/decoding/pred_*; writes results/summary/*.tsv and registry entries.
Usage: python -I src/inv_summarise.py main"""
import os, sys, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
from inv_registry import Registry
DEC = os.path.join(ic.P5, "investigation", "results", "decoding"); SUM = os.path.join(ic.P5, "investigation", "results", "summary"); os.makedirs(SUM, exist_ok=True)
REG = Registry()

def load(cohort, tag, w):
    p = os.path.join(DEC, f"pred_{cohort}_{tag}_{w}.tsv.gz")
    return pd.read_csv(p, sep="\t") if os.path.exists(p) else None

def animal_auc(P, label="instr", min_each=5):
    """P: predictions of ONE decoder. Session AUC (pooled over folds) -> animal AUC weighted by number of targets; plus pooled-animal AUC (stage-A style)."""
    rows = []
    for (a, s), g in P.groupby(["subject_id", "session"]):
        v, n = ic.session_auc(g, min_each, label); rows.append(dict(subject_id=a, session=s, auc=v, n=n))
    S = pd.DataFrame(rows)
    out = []
    for a, g in S.groupby("subject_id"):
        ok = g.dropna(subset=["auc"])
        pa = P[(P.subject_id == a) & P[label].isin(["R", "L"])]
        pooled = ic.auc((pa[label] == "R").astype(int), pa.score) if len(pa) else np.nan
        out.append(dict(subject_id=a, n_sessions=len(ok), n_targets=int(ok.n.sum()), auc=float(np.average(ok.auc, weights=ok.n)) if len(ok) else np.nan, auc_pooled=pooled))
    return pd.DataFrame(out).dropna(subset=["auc"]), S

def common(P):
    k = P.groupby(["session", "pos"]).decoder.nunique(); keep = k[k == P.decoder.nunique()].index
    return P.set_index(["session", "pos"]).loc[keep].reset_index()

def evalset(P, es):
    return P[P.hist_class == "PN"] if es == "PN" else P

def summarise_dec(cohort, w, es="PN", support="common", tag="main", decs=ic.DECODERS):
    P = load(cohort, tag, w)
    if P is None or not len(P): return None
    P = evalset(P, es)
    if support == "common": P = common(P)
    res, animals = {}, {}
    for d in decs:
        Pd = P[P.decoder == d]
        if not len(Pd): continue
        A, S = animal_auc(Pd); st = ic.cohort_stats(A.auc.values, 0.5)
        st.update(decoder=d, window=w, evalset=es, support=support, cohort=cohort, n_targets=int(len(Pd)), n_sessions=int(Pd.session.nunique()),
                  n_ge055=int((A.auc >= 0.55).sum()), pooled_mean=float(A.auc_pooled.mean()))
        res[d] = st; animals[d] = A.set_index("subject_id")
    return res, animals

def paired(animals, a, b):
    x = animals[a].auc.sub(animals[b].auc).dropna(); st = ic.cohort_stats(x.values, 0.0); st.update(pair=f"{a}-{b}"); return st

if __name__ == "__main__":
    allrows, prows, arows = [], [], []
    for cohort in ("thal", "alm"):
        for w in ic.WINDOW_ORDER:
            for es in (("PN", "ALL") if cohort == "thal" else ("PN",)):
                for support in ("common", "full"):
                    r = summarise_dec(cohort, w, es, support)
                    if r is None: continue
                    res, animals = r
                    allrows += list(res.values())
                    for d, A in animals.items():
                        for a, row in A.iterrows(): arows.append(dict(cohort=cohort, window=w, evalset=es, support=support, decoder=d, subject_id=a, auc=row.auc, auc_pooled=row.auc_pooled, n_targets=row.n_targets, n_sessions=row.n_sessions))
                    if support == "common":
                        for a, b in (("D1", "D0"), ("D2", "D0"), ("D2", "D1")):
                            if a in animals and b in animals:
                                st = paired(animals, a, b); st.update(cohort=cohort, window=w, evalset=es); prows.append(st)
    pd.DataFrame(allrows).to_csv(os.path.join(SUM, "decoder_cohort.tsv"), sep="\t", index=False)
    pd.DataFrame(arows).to_csv(os.path.join(SUM, "decoder_animals.tsv"), sep="\t", index=False)
    pd.DataFrame(prows).to_csv(os.path.join(SUM, "decoder_paired.tsv"), sep="\t", index=False)
    print("summaries written", len(allrows), len(prows), len(arows))
