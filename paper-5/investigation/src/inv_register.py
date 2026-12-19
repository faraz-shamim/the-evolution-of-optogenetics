"""Register every number of the exploratory investigation that the manuscript uses and emit numbers_inv.tex (macros \\XNum...). Run after all summaries exist.
Usage: python -I src/inv_register.py"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
from inv_registry import Registry
INV = ic.P5 + "/investigation"; SUM = INV + "/results/summary"; INJ = INV + "/results/injection"
R = Registry()
rd = lambda f: pd.read_csv(f"{SUM}/{f}", sep="\t")
C = rd("decoder_cohort.tsv"); PD = rd("decoder_paired.tsv"); T = rd("temporal_paired_vs_W1.tsv")
sup = json.load(open(f"{SUM}/decoder_support.json")); S = rd("decoder_support.tsv"); dr = json.load(open(f"{SUM}/decision_readings.json"))
src = "investigation/results/summary/decoder_cohort.tsv"
# ---- A/B: decoders and windows, thalamic and ALM cohorts (E_PN, common support)
for cohort, pre in (("thal", "dec"), ("alm", "alm")):
    x = C[(C.cohort == cohort) & (C.evalset == "PN") & (C.support == "common")]
    for _, r in x.iterrows():
        k = f"{pre}_{r.window}_{r.decoder}"
        R.add(k + "_mean", r["mean"], 3, src); R.add(k + "_lo", r["lo"], 3, src); R.add(k + "_hi", r["hi"], 3, src); R.add(k + "_n55", int(r.n_ge055), 0, src)
        R.add(k + "_pooled", r["pooled_mean"], 3, src); R.add(k + "_targets", int(r.n_targets), 0, src); R.add(k + "_sessions", int(r.n_sessions), 0, src)
        R.add(k + "_loomin", r["loo_min"], 3, src); R.add(k + "_loomax", r["loo_max"], 3, src)
    R.add(f"{pre}_nanimals", int(x.n.iloc[0]), 0, src)
    R.add(f"{pre}_max_mean", float(x["mean"].max()), 3, src); R.add(f"{pre}_min_mean", float(x["mean"].min()), 3, src)
    R.add(f"{pre}_max_window", x.loc[x["mean"].idxmax(), "window"].replace("_", ""), 0, src)
x = C[(C.cohort == "thal") & (C.evalset == "ALL") & (C.support == "common")]
for _, r in x[x.decoder == "D0"].iterrows():
    k = f"all_{r.window}_{r.decoder}"; R.add(k + "_mean", r["mean"], 3, src); R.add(k + "_n55", int(r.n_ge055), 0, src)
for cohort, pre in (("thal", "pair"), ("alm", "almpair")):
    x = PD[(PD.cohort == cohort) & (PD.evalset == "PN")]
    for _, r in x.iterrows():
        a, b = r.pair.split("-"); k = f"{pre}_{r.window}_{a}_{b}"
        R.add(k + "_mean", r["mean"], 3, "investigation/results/summary/decoder_paired.tsv", sign=True); R.add(k + "_lo", r["lo"], 3, "investigation/results/summary/decoder_paired.tsv", sign=True); R.add(k + "_hi", r["hi"], 3, "investigation/results/summary/decoder_paired.tsv", sign=True)
for _, r in T[~T.contrast.str.contains("specific")].iterrows():
    k = f"tpair_{r.window}_{r.decoder}"
    R.add(k + "_mean", r["mean"], 3, "investigation/results/summary/temporal_paired_vs_W1.tsv", sign=True); R.add(k + "_lo", r["lo"], 3, "investigation/results/summary/temporal_paired_vs_W1.tsv", sign=True); R.add(k + "_hi", r["hi"], 3, "investigation/results/summary/temporal_paired_vs_W1.tsv", sign=True)
# ---- support, frozen readout and regularisation
s = "investigation/results/summary/decoder_support.json"
R.add("sup_D0_all", sup["W1_support"]["per_decoder"]["D0"]["rows"], 0, s); R.add("sup_D1_all", sup["W1_support"]["per_decoder"]["D1"]["rows"], 0, s)
R.add("sup_D0_pn", sup["W1_support"]["per_decoder_PN"]["D0"], 0, s); R.add("sup_D1_pn", sup["W1_support"]["per_decoder_PN"]["D1"], 0, s)
R.add("sup_only_d1d2", sup["W1_support"]["only_D1D2"], 0, s); R.add("sup_common_pn", sup["W1_support"]["common_PN"], 0, s); R.add("sup_common_sessions", sup["W1_support"]["common_sessions"], 0, s)
fz = sup["frozen_on_common_PN"]; R.add("frozen_mean", fz["mean"], 3, s); R.add("frozen_lo", fz["lo"], 3, s); R.add("frozen_hi", fz["hi"], 3, s); R.add("frozen_n55", fz["n_ge055"], 0, s); R.add("frozen_targets", fz["n_targets"], 0, s)
w1 = S[(S.cohort == "thal") & (S.window == "W1")].iloc[0]; R.add("c_low_W1", 100 * w1.C_001, 0, "investigation/results/summary/decoder_support.tsv")
th = S[S.cohort == "thal"]; R.add("c_low_min", 100 * th.C_001.min(), 0, "investigation/results/summary/decoder_support.tsv"); R.add("c_low_max", 100 * th.C_001.max(), 0, "investigation/results/summary/decoder_support.tsv")
R.add("kept_median", float(th.kept_median.median()), 0, "investigation/results/summary/decoder_support.tsv"); R.add("kept_min", int(th.kept_min.min()), 0, "investigation/results/summary/decoder_support.tsv"); R.add("kept_max", int(th.kept_max.max()), 0, "investigation/results/summary/decoder_support.tsv")
al = S[S.cohort == "alm"]; R.add("alm_kept_median", float(al.kept_median.median()), 0, "investigation/results/summary/decoder_support.tsv"); R.add("alm_kept_max", int(al.kept_max.max()), 0, "investigation/results/summary/decoder_support.tsv")
# ---- readings of the plan
t = dr["temporal"]; R.add("read_weak", "yes" if t["weak_throughout"] else "no", 0, "investigation/results/summary/decision_readings.json"); R.add("read_shift", "yes" if t["temporal_shift"] else "no", 0, "investigation/results/summary/decision_readings.json")
R.add("gate_ncand", dr["gate"]["n_candidates"], 0, "investigation/results/summary/decision_readings.json"); R.add("gate_ncrit_i", dr["gate"]["n_crit_i"], 0, "investigation/results/summary/decision_readings.json"); R.add("gate_ncrit_ii", dr["gate"]["n_crit_ii"], 0, "investigation/results/summary/decision_readings.json")
if "positive_control" in dr: R.add("pc_recovered", "yes" if dr["positive_control"]["recovered"] else "no", 0, "investigation/results/summary/decision_readings.json")
# ---- synthetic injection
I = pd.read_csv(f"{INJ}/injection_summary.tsv", sep="\t"); meta = json.load(open(f"{INJ}/injection_meta.json")); ex = json.load(open(f"{INJ}/exactness_check.json"))
for _, r in I.iterrows():
    k = f"inj_d{int(round(r.delta*100)):02d}"; s = "investigation/results/injection/injection_summary.tsv"
    R.add(k + "_detect", 100 * r.p_ci95_excludes_zero, 1, s); R.add(k + "_equiv", 100 * r.p_equivalence_90_in_pm010, 1, s); R.add(k + "_half", r.mean_half95, 3, s); R.add(k + "_est", r.mean_estimate, 3, s); R.add(k + "_rel", 100 * r.delta / 0.139, 0, s)
R.add("inj_ndraws", int(I.n_draws.iloc[0]), 0, "investigation/results/injection/injection_summary.tsv"); R.add("inj_sd_est", I.sd_estimate.iloc[0], 3, "investigation/results/injection/injection_summary.tsv")
R.add("inj_obs_half", ex["observed_half95"], 3, "investigation/results/injection/exactness_check.json")
# ---- raw-scale secondary contrast of the primary analysis (E2, saved by the primary run; reported in the Supplement)
e2 = json.load(open(ic.P5 + "/results/endpoint/primary_summary.json"))["E2_raw"]; s2 = "results/endpoint/primary_summary.json"
R.add("e2_mean", e2["mean"], 3, s2, sign=True); R.add("e2_lo", e2["ci95_lo"], 3, s2, sign=True); R.add("e2_hi", e2["ci95_hi"], 3, s2, sign=True)
R.add("e2_dpn", e2["D_PN_mean"], 3, s2); R.add("e2_n", e2["n_animals"], 0, s2)
R.add("inj_d80", "not reached" if meta["delta_detectability_80"] is None else f"{meta['delta_detectability_80']:.2f}", 0, "investigation/results/injection/injection_meta.json")
# ---- instruction versus choice
from collections import Counter
for cohort, pre, sfx in (("thal", "ch", ""), ("alm", "chalm", "_alm")):
    Cc = rd(f"choice_cohort{sfx}.tsv"); srcc = f"investigation/results/summary/choice_cohort{sfx}.tsv"
    for w in ("W1", "DLY_ALL"):
        for d in ("D0", "D1", "D2"):
            x = Cc[(Cc.window == w) & (Cc.decoder == d)]
            for _, r in x.iterrows():
                k = f"{pre}_{w}_{d}_{r.quantity}"; sg = r.quantity.startswith(("choice_label", "choice_trained"))
                R.add(k + "_mean", r["mean"], 3, srcc, sign=sg); R.add(k + "_lo", r["lo"], 3, srcc, sign=sg); R.add(k + "_hi", r["hi"], 3, srcc, sign=sg); R.add(k + "_n", int(r.n), 0, srcc)
    cr = json.load(open(f"{SUM}/choice_readings{sfx}.json")); cnt = Counter(v["reading"] for v in cr.values()); sr = f"investigation/results/summary/choice_readings{sfx}.json"
    R.add(f"{pre}_nread", len(cr), 0, sr); R.add(f"{pre}_ncd", cnt.get("choice-dominated", 0), 0, sr); R.add(f"{pre}_nid", cnt.get("instruction-dominated", 0), 0, sr); R.add(f"{pre}_nnd", cnt.get("not distinguished", 0), 0, sr)
# ---- population size
for cohort, pre in (("thal", "t"), ("alm", "a")):
    pc = f"{SUM}/size_curve_{cohort}.tsv"
    if not os.path.exists(pc): continue
    sc = f"investigation/results/summary/size_curve_{cohort}.tsv"; ss = f"investigation/results/summary/size_slope_{cohort}.tsv"; sb = f"investigation/results/summary/size_between_{cohort}.tsv"
    for _, r in pd.read_csv(pc, sep="\t").iterrows():
        k = f"size_{pre}_{r.window}_{r.decoder}_{r.level}"
        R.add(k + "_mean", r["mean"], 3, sc); R.add(k + "_lo", r["lo"], 3, sc); R.add(k + "_hi", r["hi"], 3, sc); R.add(k + "_sess", int(r.n_sessions), 0, sc)
    for _, r in pd.read_csv(f"{SUM}/size_slope_{cohort}.tsv", sep="\t").iterrows():
        k = f"slope_{pre}_{r.window}_{r.decoder}"
        R.add(k + "_mean", r["mean"], 3, ss, sign=True); R.add(k + "_lo", r["lo"], 3, ss, sign=True); R.add(k + "_hi", r["hi"], 3, ss, sign=True)
        R.add(k + "_npos", int(r.n_sessions_pos_slope), 0, ss); R.add(k + "_nsess", int(r.n_sessions), 0, ss)
    cc = pd.read_csv(pc, sep="\t"); R.add(f"size_{pre}_nanimals", int(cc.n.iloc[0]), 0, sc)
    R.add(f"size_{pre}_full_max", float(cc[cc.level == "full"]["mean"].max()), 3, sc)
    sl = pd.read_csv(f"{SUM}/size_slope_{cohort}.tsv", sep="\t"); ssl = f"investigation/results/summary/size_slope_{cohort}.tsv"
    R.add(f"slope_{pre}_min", float(sl["mean"].min()), 3, ssl, sign=True); R.add(f"slope_{pre}_max", float(sl["mean"].max()), 3, ssl, sign=True)
    R.add(f"slope_{pre}_nlo_pos", int((sl["lo"] > 0).sum()), 0, ssl); R.add(f"slope_{pre}_ncomb", int(len(sl)), 0, ssl)
    se = f"investigation/results/summary/size_eligibility_{cohort}.tsv"
    for _, r in pd.read_csv(f"{SUM}/size_eligibility_{cohort}.tsv", sep="\t").iterrows():
        R.add(f"elig_{pre}_{r.window}_{r.level}", int(r.sessions_usable), 0, se)      # sessions with a usable fold at this size (see inv_size.py)
        R.add(f"attempt_{pre}_{r.window}_{r.level}", int(r.sessions_attempted), 0, se); R.add(f"short_{pre}_{r.window}_{r.level}", int(r.sessions_short), 0, se)
        R.add(f"validdraws_{pre}_{r.window}_{r.level}", int(r.valid_draws_D0), 0, se); R.add(f"possdraws_{pre}_{r.window}_{r.level}", int(r.possible_draws_D0), 0, se)
    if os.path.exists(f"{SUM}/size_between_{cohort}.tsv"):
        for _, r in pd.read_csv(f"{SUM}/size_between_{cohort}.tsv", sep="\t").iterrows():
            k = f"between_{pre}_{r.window}_{r.decoder}"
            for c_ in ("rho_sessions", "rho_sessions_lo", "rho_sessions_hi", "rho_within_animal", "rho_within_lo", "rho_within_hi", "rho_between_animals"): R.add(f"{k}_{c_}", r[c_], 2, sb, sign=True)
            R.add(k + "_nsess", int(r.n_sessions), 0, sb); R.add(k + "_umin", r.units_min, 0, sb); R.add(k + "_umax", r.units_max, 0, sb)
R.add("registered_n", len(R.rows) + 1, 0, "investigation/results/registry/result_registry_investigation.tsv")
os.makedirs(f"{INV}/results/registry", exist_ok=True)
R.write(f"{INV}/results/registry/result_registry_investigation.tsv", f"{INV}/results/registry/numbers_inv.tex")
print(len(R.rows), "registered; e.g.", [r["macro"] for r in list(R.rows.values())[:3]])
