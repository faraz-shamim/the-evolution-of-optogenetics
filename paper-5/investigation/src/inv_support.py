"""Analytical support of the decoders, hyperparameter diagnostics and the frozen readout on the common observations (plan section 2, 'support reporting')."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic, inv_summarise as sm
SUM = sm.SUM; DEC = sm.DEC
out = {}
P = sm.load("thal", "main", "W1")
per = P.groupby("decoder").agg(rows=("score", "size"), sessions=("session", "nunique"), animals=("subject_id", "nunique")).to_dict("index")
perPN = P[P.hist_class == "PN"].groupby("decoder").size().to_dict()
k = P.groupby(["session", "pos"]).decoder.nunique(); common_keys = k[k == 3].index
cm = P.set_index(["session", "pos"]).loc[common_keys].reset_index(); cm_pn = cm[(cm.hist_class == "PN")]
out["W1_support"] = dict(per_decoder=per, per_decoder_PN=perPN, common_all=int(cm.decoder.eq("D0").sum()), common_PN=int(cm_pn.decoder.eq("D0").sum()), common_sessions=int(cm.session.nunique()),
                         only_D1D2=int(len(set(map(tuple, P[P.decoder == "D1"][["session", "pos"]].values)) - set(map(tuple, P[P.decoder == "D0"][["session", "pos"]].values)))))
# existing frozen readout on the same targets
F = pd.read_csv(os.path.join(ic.P5, "results", "endpoint", "scores_primary.tsv.gz"), sep="\t")
F = F.rename(columns={"s_scaled": "score"}); F["decoder"] = "F"
out["frozen_support"] = dict(targets=int(len(F)), PN=int((F.hist_class == "PN").sum()), sessions=int(F.session.nunique()))
FP = F[F.hist_class == "PN"]
keys = set(map(tuple, cm_pn[cm_pn.decoder == "D0"][["session", "pos"]].values))
Fc = FP[[(s, p) in keys for s, p in zip(FP.session, FP.pos)]]
A_f, _ = sm.animal_auc(Fc); st = ic.cohort_stats(A_f.auc.values, 0.5); st.update(n_targets=int(len(Fc)), n_ge055=int((A_f.auc >= 0.55).sum()))
out["frozen_on_common_PN"] = st
A_f2, _ = sm.animal_auc(FP); st2 = ic.cohort_stats(A_f2.auc.values, 0.5); st2.update(n_targets=int(len(FP)), n_ge055=int((A_f2.auc >= 0.55).sum()), pooled_mean=float(A_f2.auc_pooled.mean()))
out["frozen_on_own_PN"] = st2
# folds, null axes, C selection (all windows, thalamic and ALM)
rows = []
for cohort in ("thal", "alm"):
    for w in ic.WINDOW_ORDER:
        p = os.path.join(DEC, f"diag_{cohort}_main_{w}.tsv")
        if not os.path.exists(p): continue
        d = pd.read_csv(p, sep="\t"); Cs = [c for s in d.C.dropna() for c in json.loads(s)]
        Pw = sm.load(cohort, "main", w); n0 = Pw[Pw.decoder == "D0"].shape[0]; n1 = Pw[Pw.decoder == "D1"].shape[0]
        kept = [x for s in d.kept.dropna() for x in json.loads(s)]
        rows.append(dict(cohort=cohort, window=w, sessions=int(d.session.nunique()), folds_ok=int(d.folds_ok.sum()), folds_skipped=int(d.folds_skipped.sum()), targets_D0=int(n0), targets_D1=int(n1), targets_D1_not_D0=int(n1 - n0),
                         C_001=float(np.mean(np.isclose(Cs, 0.01))), C_01=float(np.mean(np.isclose(Cs, 0.1))), C_1=float(np.mean(np.isclose(Cs, 1.0))), C_10=float(np.mean(np.isclose(Cs, 10.0))),
                         kept_median=float(np.median(kept)), kept_min=int(np.min(kept)), kept_max=int(np.max(kept))))
S = pd.DataFrame(rows); S.to_csv(os.path.join(SUM, "decoder_support.tsv"), sep="\t", index=False)
json.dump(out, open(os.path.join(SUM, "decoder_support.json"), "w"), indent=1, default=str)
pd.set_option("display.width", 220); print(S.round(3).to_string()); print(json.dumps(out, indent=1, default=str)[:3500])
