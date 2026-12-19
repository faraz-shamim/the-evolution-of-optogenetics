"""Derive a few summary numbers from saved outputs, register every manuscript number in the result registry, emit manuscript/numbers.tex.
Run from anywhere:  python -I src/p5i_register.py
Registry tool: shared/methods/result_registry.py (functions imported, not re-implemented)."""
import os, sys, json, re, datetime as dt
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); PAPER = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.abspath(os.path.join(PAPER, "..", "..", "shared", "methods"))); sys.path.insert(0, os.path.join(PAPER, "tools"))   # tools/ holds a copy of the registry helper inside the author package
import numpy as np, pandas as pd, pathlib, result_registry as rr
R = lambda p: os.path.join(PAPER, "results", p)

# ---------------- derived numbers (computed from saved outputs only) ----------------
sens = pd.read_csv(R("endpoint/sensitivity_set.tsv"), sep="\t"); sens = sens[sens.label != "primary"]
e4 = json.load(open(R("pairs/checks_summary.json")))["E4"]["W1_late_delay_0.65-1.25"]
e4s = json.load(open(R("pairs/E4_sensitivity.json")))
loao = pd.read_csv(R("endpoint/primary_loao.tsv"), sep="\t"); ab = pd.read_csv(R("endpoint/primary_animal_bootstrap.tsv"), sep="\t")
ar = pd.read_csv(R("endpoint/stageA_animal_readout.tsv"), sep="\t"); ea = pd.read_csv(R("endpoint/primary_E1_scaled_SD_animals.tsv"), sep="\t")
ps = json.load(open(R("endpoint/primary_summary.json")))["E1_scaled_SD"]; half = (ps["ci95_hi"] - ps["ci95_lo"]) / 2
bm = json.load(open(R("benchmark/benchmark_summary.json")))["same_trial_rates"]
D = dict(
    sens_n=int(len(sens)), sens_ci_excl_zero=int(((sens.ci95_lo > 0) | (sens.ci95_hi < 0)).sum()), sens_mean_min=float(sens["mean"].min()), sens_mean_max=float(sens["mean"].max()),
    sens_halfwidth_min=float(((sens.ci95_hi - sens.ci95_lo) / 2).min()), sens_halfwidth_max=float(((sens.ci95_hi - sens.ci95_lo) / 2).max()),
    primary_halfwidth=float(half), primary_halfwidth_over_intact=float(half / ps["D_PN_mean"]),
    loao_mean_min=float(loao["mean"].min()), loao_mean_max=float(loao["mean"].max()), loao_ci_excl_zero=int(((loao.ci95_lo > 0) | (loao.ci95_hi < 0)).sum()),
    animal_boot_halfwidth_min=float(((ab.boot_hi - ab.boot_lo) / 2).min()), animal_boot_halfwidth_max=float(((ab.boot_hi - ab.boot_lo) / 2).max()),
    animal_boot_ci_excl_zero=int(((ab.boot_lo > 0) | (ab.boot_hi < 0)).sum()),
    auc_min=float(ar.auc.min()), auc_max=float(ar.auc.max()), animals_auc_gt_050=int((ar.auc > 0.5).sum()),
    animals_pos_delta=int((ea.delta > 0).sum()), animals_neg_delta=int((ea.delta < 0).sum()),
    e4_rel_pct_mean=100 * e4["rel_change"]["mean"], e4_rel_pct_lo=100 * e4["rel_change"]["lo"], e4_rel_pct_hi=100 * e4["rel_change"]["hi"],
    e4_animals_pos=int(sum(v > 0 for v in e4["each"].values())),
    e4_loao_min=float(min(v["mean"] for v in e4s["loao"].values())), e4_loao_max=float(max(v["mean"] for v in e4s["loao"].values())),
    e4_loao_ci_excl_zero=int(sum((v["lo"] > 0) or (v["hi"] < 0) for v in e4s["loao"].values())),
    bm_pct_lower=100 * bm["primary_20_120"]["frac_lower"], bm_shift_pct_lower=100 * bm["shifted_92_192"]["frac_lower"],
    bm_pct_sig_lower=100 * bm["primary_20_120"]["n_sig_lower"] / bm["primary_20_120"]["units"],
    bm_rate_reduction_pct=100 * (1 - bm["primary_20_120"]["ratio_of_means"]), pub_pct_inhibited=100 * 190 / 201, pub_pct_sig=100 * 139 / 201,
    margin_over_primary_halfwidth=float(0.10 / half),
)
_ts = pd.read_csv(R("pairs/trials_status.tsv.gz"), sep="\t"); _act = _ts[(_ts.active == True) & (_ts.performed == True)]
_pl = float((_act.status == "L").mean()); _nL = json.load(open(R("pairs/stage0_summary.json")))["L_followed_by_performed"]
D.update(light_share_active_pct=100 * _pl, expected_LL_pairs_if_independent=_pl * _nL)
_u = pd.read_csv(R("inventory/units.tsv"), sep="\t"); _f = pd.read_csv(R("inventory/files.tsv"), sep="\t"); _cs = set(_ts.session.unique()); _uc = _u[_u.session.isin(_cs)]
_ua = _u[_u.session.isin(set(_f[_f.rec_region.astype(str) == "ALM"].session))]
D.update(cohort_units=int(len(_uc)), cohort_wide_units=int((_uc.cell_type == "Wide width spiking").sum()), thal_ap_abs_min=float(abs(_uc.unit_z).min()), thal_ap_abs_max=float(abs(_uc.unit_z).max()),
         alm_ap_min=float(_ua.unit_z.min()), alm_ap_max=float(_ua.unit_z.max()), animal_boot_hi_max=float(ab.boot_hi.max()))
_rv = json.load(open(R("revision_r1/revision_r1_summary.json")))
_sf = _rv["successor_flow"]; _tr = _rv["target_responses_E1"]; _h3 = _rv["hist_t3"]; _sp = _rv["light_spacing"]["counts"]
D.update(succ_pct_L_after_N=100 * _sf["share_L_after_N"], succ_pct_O_after_N=100 * _sf["share_O_after_N"], succ_pct_N_after_N=100 * _sf["share_N_after_N"],
         early_pct_PL=100 * _tr["PL"]["early_lick"] / _tr["PL"]["total"], early_pct_PN=100 * _tr["PN"]["early_lick"] / _tr["PN"]["total"],
         t3_pct_PN_light=100 * _h3["PN"]["L"] / sum(_h3["PN"].values()), spacing_in_3_6=int(sum(_sp[k] for k in ("g3", "g4", "g5", "g6"))), spacing_outside_3_6=int(_rv["light_spacing"]["n_pairs"] - sum(_sp[k] for k in ("g3", "g4", "g5", "g6"))),
         pub_relaxed_ratio_pct=36)
_tm = [_rv["E1_t3_matched"][k] for k in ("t3n", "t3nperf", "t34n", "t34nperf", "pn_t3l", "pn_t4l", "pn_none")]
_nc = json.load(open(R("endpoint/negcontrol_summary.json")))["scaled"]
_fi = _f[_f.session.isin(_cs)].drop_duplicates("subject_id")
D.update(tmatch_mean_min=float(min(v["mean"] for v in _tm)), tmatch_mean_max=float(max(v["mean"] for v in _tm)), tmatch_ci_excl_zero=int(sum((v["ci95_lo"] > 0) or (v["ci95_hi"] < 0) for v in _tm)), tmatch_n=int(len(_tm)),
         nc_halfwidth=float((_nc["ci95_hi"] - _nc["ci95_lo"]) / 2), cohort_laser_nm=int(round(float(_f[_f.session.isin(_cs)].opto_wavelength.astype(float).iloc[0]))),
         cohort_male_animals=int((_fi.sex == "M").sum()), cohort_animals_listed=int(len(_fi)))   # source-reported (Guo et al. 2017 Methods): units within 1.0 mm of the VM/VAL centre, first 100 ms of inhibition
_mf = pd.read_csv(R("data_manifest/nwb_assets_manifest.tsv"), sep="\t")
D.update(files_total=int(len(_mf)), files_digest_match=int(_mf.recomputed_equals_archive.sum()), files_digest_missing=int(_mf.archive_digest.isna().sum()), cohort_files=int(_mf.in_primary_cohort.sum()),
         cohort_files_digest_match=int((_mf.in_primary_cohort & _mf.recomputed_equals_archive).sum()))
D.update(animal4_boot_hi=float(ab[ab.subject_id == "anm00260488"].boot_hi.iloc[0]), animal4_boot_lo=float(ab[ab.subject_id == "anm00260488"].boot_lo.iloc[0]))
_rs = json.load(open(R("respecified/respecified_summary.json")))
_vs = _rs["variants"]
D.update(e4cov_rel_pct_mean=100 * _rs["E4"]["cover_W1"]["rel"]["mean"], e4cov_rel_pct_lo=100 * _rs["E4"]["cover_W1"]["rel"]["lo"], e4cov_rel_pct_hi=100 * _rs["E4"]["cover_W1"]["rel"]["hi"],
         rs_e1_min=float(min(v["E1_mean"] for v in _vs.values())), rs_e1_max=float(max(v["E1_mean"] for v in _vs.values())),
         rs_e1_lo_min=float(min(v["E1_ci95_lo"] for v in _vs.values())), rs_e1_hi_max=float(max(v["E1_ci95_hi"] for v in _vs.values())),
         rs_nc_min=float(min(v["NC_mean"] for v in _vs.values())), rs_nc_max=float(max(v["NC_mean"] for v in _vs.values())),
         rs_auc_min=float(min(v["PN_auc_mean"] for v in _vs.values())), rs_auc_max=float(max(v["PN_auc_mean"] for v in _vs.values())),
         rs_unobs_w1_targets=int(_rs["coverage"]["W1"]["target_PL"]["all"]["n_unobserved"] + _rs["coverage"]["W1"]["target_PN"]["all"]["n_unobserved"]),
         rs_unobs_w1_targets_early=int(_rs["coverage"]["W1"]["target_PL"]["early_lick"]["n_unobserved"] + _rs["coverage"]["W1"]["target_PN"]["early_lick"]["n_unobserved"]))
json.dump(D, open(R("endpoint/derived_numbers.json"), "w"), indent=1)
# registry paths split on "."; window keys contain dots, so re-key copies of those outputs (values unchanged)
KEYMAP = {"W1_late_delay_0.65-1.25": "w", "S1_0.30-1.25": "wone", "S2_early_0-0.6": "wtwo", "pre_trial_baseline_0.5s_before_pole_in_(after_intervention)": "pre", "E5_perf": "perf", "E5_early": "early", "E5_noresp": "noresp"}
cs_all = json.load(open(R("pairs/checks_summary.json"))); json.dump({KEYMAP[k]: v for k, v in cs_all["E4"].items()}, open(R("pairs/E4_windows_safe.json"), "w"), indent=1)
sf = json.load(open(R("pairs/signflip_p_E4_E5.json"))); json.dump({KEYMAP[k]: v for k, v in sf.items()}, open(R("pairs/signflip_safe.json"), "w"), indent=1)

# ---------------- claim spec ----------------
RUN = "p5i-" + dt.date(2026, 12, 16).isoformat(); DV = "DANDI:000009 v0.220126.1903"
S = []  # (id, estimand, script, file, field, fmt, n, location)
def add(i, est, script, f, field, fmt="{}", n="", loc="Results"): S.append((i, est, script, f, field, fmt, n, loc))
def addmany(prefix, est, script, f, base, fields, fmt, n="", loc="Results"):
    for k in fields: add(f"{prefix}_{k.replace('.', '_')}", f"{est}: {k}", script, f, f"{base}.{k}" if base else k, fmt, n, loc)
st0 = "pairs/stage0_summary.json"
for k in ("sessions", "animals", "rows", "performed_active_rows", "interior_nonperforming_rows", "rows_outside_active", "consecutive_L_pairs", "L_followed_by_performed", "L_total_with_successor", "pairs_PL", "pairs_PN", "targets_noLight_performed_active", "status_counts.N", "status_counts.L", "status_counts.O",
          "drop_reasons.eligible", "drop_reasons.history_not_performed", "drop_reasons.history_outside_active", "drop_reasons.interval_gt_30s", "drop_reasons.other_light_in_history", "drop_reasons.second_previous_light"):
    add("cohort_" + k.replace(".", "_"), f"stage-0 cohort count {k}", "p5i_pairs.py", st0, k, "{:,d}", "", "Methods/Results")
sa = "endpoint/stageA_summary.json"
for k, fmt in (("sessions_scored", "{:d}"), ("targets", "{:,d}"), ("folds_ok", "{:d}"), ("folds_skipped", "{:d}"), ("D_intact_mean", "{:.2f}"), ("auc_mean", "{:.2f}"), ("animals_auc_ge_055", "{:d}"), ("noise_floor.cohort_mean_sd", "{:.3f}"), ("noise_floor.cohort_mean_abs95", "{:.2f}")):
    add("stagea_" + k.replace(".", "_"), f"history-blind readout gate: {k}", "p5i_stageA.py", sa, k, fmt, "", "Results")
pj = "endpoint/primary_summary.json"
for blk, pre in (("E1_scaled_SD", "primary"), ("E2_raw", "raw"), ("E1_readout_pass_subset", "passsub"), ("E3_offset", "offset")):
    for k in ("mean", "ci95_lo", "ci95_hi", "p_signflip"):
        add(f"{pre}_{k}", f"{blk} {k}", "p5i_stageB.py", pj, f"{blk}.{k}", "{:.3f}" if k != "p_signflip" else "{:.2f}", "7 animals", "Results")
for k, fmt in (("ci90_lo", "{:.3f}"), ("ci90_hi", "{:.3f}"), ("min", "{:.2f}"), ("max", "{:.2f}"), ("n_sessions", "{:d}"), ("n_pairs_PL", "{:,d}"), ("n_pairs_PN", "{:,d}"), ("D_PN_mean", "{:.2f}"), ("D_PN_min", "{:.2f}"), ("D_PL_mean", "{:.2f}")):
    add("primary_" + k, f"E1 {k}", "p5i_stageB.py", pj, f"E1_scaled_SD.{k}", fmt, "7 animals", "Results")
add("passsub_n", "readout-passing subset size", "p5i_stageB.py", pj, "E1_readout_pass_subset.n", "{:d}", "", "Results")
add("ivw_mean", "inverse-variance cohort mean", "p5i_stageB.py", pj, "E1_inverse_variance_cohort.mean", "{:.3f}", "", "Results"); add("ivw_se", "inverse-variance cohort SE", "p5i_stageB.py", pj, "E1_inverse_variance_cohort.se", "{:.3f}", "", "Results")
nc = "endpoint/negcontrol_summary.json"
for k, fmt in (("mean", "{:.3f}"), ("ci95_lo", "{:.3f}"), ("ci95_hi", "{:.3f}"), ("p_signflip", "{:.2f}"), ("D_PN_mean", "{:.2f}")): add("nc_" + k, f"negative control {k}", "p5i_stageB.py", nc, f"scaled.{k}", fmt, "7 animals", "Results")
pl = "endpoint/placebo_summary.json"
for k, fmt in (("null_sd", "{:.3f}"), ("null_abs95", "{:.2f}"), ("p_perm", "{:.2f}"), ("false_exclusion_rate_95CI", "{:.3f}"), ("equivalence_rate_at_margin", "{:.3f}")): add("perm_" + k, f"label-permutation placebo {k}", "p5i_stageB.py", pl, f"label_permutation.{k}", fmt, "2000 draws", "Results")
for k, fmt in (("null_sd", "{:.3f}"), ("false_exclusion_rate_95CI", "{:.3f}"), ("equivalence_rate_at_margin", "{:.3f}")): add("split_" + k, f"PN split placebo {k}", "p5i_stageB.py", pl, f"placebo_split_PN.{k}", fmt, "500 draws", "Results")
dn = "endpoint/derived_numbers.json"
for k, v in D.items():
    fmt = "{:,d}" if (isinstance(v, int) and k.startswith("spacing_in")) else "{:d}" if isinstance(v, int) else "{:.0f}" if k.startswith("expected") else "{:.1f}" if k.startswith(("thal_ap", "alm_ap")) else ("{:.1f}" if k.endswith("_pct") or "_pct_" in k or k.startswith("pub_pct") or k.startswith("bm_") else "{:.2f}" if "halfwidth" in k or "over" in k else "{:.3f}")
    add("d_" + k, f"derived: {k}", "p5i_register.py", dn, k, fmt, "", "Results")
bj = "benchmark/benchmark_summary.json"; P = "same_trial_rates.primary_20_120"; H = "same_trial_rates.shifted_92_192"
for k, fmt in (("units", "{:d}"), ("animals", "{:d}"), ("ratio_of_means", "{:.2f}"), ("median_unit_ratio", "{:.2f}"), ("n_lower", "{:d}"), ("n_sig_lower", "{:d}"), ("n_sig_higher", "{:d}"), ("mean_rate_N", "{:.1f}"), ("mean_rate_L", "{:.1f}"), ("animal_ratio.mean", "{:.2f}"), ("animal_ratio.lo", "{:.2f}"), ("animal_ratio.hi", "{:.2f}"), ("animal_ratio.min", "{:.2f}"), ("animal_ratio.max", "{:.2f}")):
    add("bench_" + k.replace(".", "_"), f"same-trial benchmark {k}", "p5i_checks.py", bj, f"{P}.{k}", fmt, "390 units / 7 animals", "Results")
for k, fmt in (("ratio_of_means", "{:.2f}"), ("n_lower", "{:d}"), ("n_sig_lower", "{:d}"), ("n_sig_higher", "{:d}"), ("animal_ratio.mean", "{:.2f}")): add("shift_" + k.replace(".", "_"), f"shifted-window benchmark {k}", "p5i_checks.py", bj, f"{H}.{k}", fmt, "390 units", "Results")
for k, fmt in (("ratio_percent_of_control", "{:d}"), ("inhibited", "{:d}"), ("total", "{:d}"), ("significantly_inhibited", "{:d}")): add("pub_" + k, f"source-reported value {k}", "p5i_checks.py", bj, f"same_trial_rates.published.{k}", fmt, "", "Results/Discussion")
for blk, pre in (("instr_R", "contra"), ("instr_L", "ipsi")):
    for k, fmt in (("perf_L", "{:.2f}"), ("perf_N", "{:.2f}"), ("diff.mean", "{:.2f}"), ("diff.lo", "{:.2f}"), ("diff.hi", "{:.2f}"), ("n_pos", "{:d}")): add(f"beh_{pre}_{k.replace('.', '_')}", f"same-trial performance {blk} {k}", "p5i_checks.py", bj, f"same_trial_behaviour.{blk}.{k}", fmt, "7 animals", "Results")
for blk, pre in (("early_rate", "early"), ("noresp_rate", "noresp")):
    for k, fmt in (("L", "{:.3f}"), ("N", "{:.3f}"), ("diff.mean", "{:.3f}"), ("diff.lo", "{:.3f}"), ("diff.hi", "{:.3f}")): add(f"beh_{pre}_{k.replace('.', '_')}", f"same-trial {blk} {k}", "p5i_checks.py", bj, f"same_trial_behaviour.{blk}.{k}", fmt, "7 animals", "Results")
cj = "pairs/checks_summary.json"
for key, pre in (("W1_late_delay_0.65-1.25", "w"), ("S1_0.30-1.25", "wone"), ("S2_early_0-0.6", "wtwo"), ("pre_trial_baseline_0.5s_before_pole_in_(after_intervention)", "pre")):
    for k, fmt in (("diff_spikes_per_s.mean", "{:.2f}"), ("diff_spikes_per_s.lo", "{:.2f}"), ("diff_spikes_per_s.hi", "{:.2f}")): add(f"rate_{pre}_{k.split('.')[-1]}", f"E4 {key} {k}", "p5i_checks.py", "pairs/E4_windows_safe.json", f"{pre}.{k}", fmt, "375 units / 7 animals", "Results")
add("rate_w_units", "E4 units", "p5i_checks.py", "pairs/E4_windows_safe.json", "w.units", "{:d}", "", "Results"); add("rate_w_pn", "E4 mean no-light-history rate", "p5i_checks.py", "pairs/E4_windows_safe.json", "w.rate_PN_mean", "{:.1f}", "", "Results")
sj = "pairs/signflip_safe.json"
for k, i in (("W1_late_delay_0.65-1.25", "w"), ("S1_0.30-1.25", "wone"), ("S2_early_0-0.6", "wtwo"), ("E5_perf", "perf"), ("E5_early", "early"), ("E5_noresp", "noresp")): add(f"signflip_{i}", f"exact sign-flip p {k}", "p5i_psth.py", sj, i, "{:.3f}", "7 animals", "Results")
for k, i in (("block_stratified", "block"), ("session_mean", "sessmean")):
    for q in ("mean", "lo", "hi"): add(f"rate_{i}_{q}", f"E4 {k} {q}", "p5i_e4_sens.py", "pairs/E4_sensitivity.json", f"{k}.{q}", "{:.2f}", "", "Results")
for blk, pre in (("perf", "perf"), ("early", "early5"), ("noresp", "noresp5")):
    for k, fmt in (("PL", "{:.3f}"), ("PN", "{:.3f}"), ("diff.mean", "{:.3f}"), ("diff.lo", "{:.3f}"), ("diff.hi", "{:.3f}")): add(f"nextbeh_{pre}_{k.replace('.', '_')}", f"next-trial behaviour {blk} {k}", "p5i_checks.py", cj, f"E5.{blk}.{k}", fmt, "7 animals", "Results")
for k, fmt in (("PL", "{:.4f}"), ("PN", "{:.4f}"), ("n_rows_PL", "{:,d}"), ("n_rows_PN", "{:,d}"), ("nonperformed_PL", "{:d}"), ("nonperformed_PN", "{:d}")): add("sel_" + k, f"selection {k}", "p5i_checks.py", cj, f"selection.p_next_row_performed.{k}", fmt, "", "Results")
for k, i in (("frac_position", "pos"), ("target_instr_R_share", "tinstr"), ("prev_instr_R_share", "pinstr"), ("prev2_early_lick_share", "ptwoearly"), ("prev2_correct_share", "ptwocorr"), ("prev_correct_share_postlight", "pcorr"), ("prev_incorrect_share_postlight", "pinc"), ("prev_early_share_postlight", "pearly"), ("start_to_start_prev_to_target_s", "iti")):
    for q in ("mean", "lo", "hi"): add(f"bal_{i}_{q}", f"balance {k} {q}", "p5i_checks.py", cj, f"balance.{k}.{q}", "{:.3f}" if i != "iti" else "{:.2f}", "7 animals", "Results")

rv = "revision_r1/revision_r1_summary.json"
def addrv(i, est, field, fmt): add(i, est, "p5i_revision_r1.py", rv, field, fmt, "post hoc (review round 1)", "Results/Supplement")
for c in ("PL", "PN"):
    for k, kk in (("total", "total"), ("N_performed", "nperf"), ("N_not_performed", "nnot"), ("L", "l"), ("O", "o")): addrv(f"flow_{c}_{kk}", f"successor flow {c} {k}", f"successor_flow.{c}.{k}", "{:,d}")
    for k in ("L", "N", "O"):
        addrv(f"tthree_{c}_{k}", f"history lag 3 {c} {k}", f"hist_t3.{c}.{k}", "{:,d}"); addrv(f"tfour_{c}_{k}", f"history lag 4 {c} {k}", f"hist_t4.{c}.{k}", "{:,d}")
addrv("spacing_pairs", "light spacing pairs", "light_spacing.n_pairs", "{:,d}"); addrv("spacing_min", "light spacing minimum", "light_spacing.min_gap", "{:d}"); addrv("spacing_max", "light spacing maximum", "light_spacing.max_gap", "{:d}")
for g in (3, 4, 5, 6): addrv(f"spacing_g{g}", f"light spacing {g}", f"light_spacing.counts.g{g}", "{:,d}")
for v in ("t3n", "t3nperf", "t34n", "t34nperf", "pn_t3l", "pn_t4l", "pn_none"):
    for k, fmt in (("mean", "{:.3f}"), ("ci95_lo", "{:.3f}"), ("ci95_hi", "{:.3f}"), ("p_signflip", "{:.2f}"), ("n_pairs_PL", "{:,d}"), ("n_pairs_PN", "{:,d}"), ("n_sessions", "{:d}")): addrv(f"tmatch_{v}_{k}", f"E1 variant {v} {k}", f"E1_t3_matched.{v}.{k}", fmt)
for cl, pre in (("PN", "pnauc"), ("PL", "plauc"), ("all", "allauc")):
    for k, fmt in (("auc_mean", "{:.2f}"), ("auc_min", "{:.2f}"), ("auc_max", "{:.2f}"), ("n_ge_055", "{:d}"), ("sep_mean", "{:.2f}")): addrv(f"{pre}_{k}", f"readout {cl} {k}", f"readout.{cl}.{k}", fmt)
for m, pre in (("perf_resp_R", "brespR"), ("perf_resp_L", "brespL"), ("perf_resp_avg", "brespA"), ("correct_all_R", "ballR"), ("correct_all_L", "ballL"), ("correct_all_avg", "ballA")):
    for k, fmt in (("PL", "{:.3f}"), ("PN", "{:.3f}"), ("diff.mean", "{:.3f}"), ("diff.lo", "{:.3f}"), ("diff.hi", "{:.3f}")): addrv(f"{pre}_{k.replace('.', '_')}", f"behaviour {m} {k}", f"behaviour.{m}.{k}", fmt)
for c in ("PL", "PN"):
    for k, kk in (("early_lick", "early"), ("no_response", "noresp"), ("total", "total")): addrv(f"tgtE1_{c}_{kk}", f"E1-session targets {c} {k}", f"target_responses_E1.{c}.{k}", "{:,d}")
for k, fmt in (("primary_folds_with_targets", "{:d}"), ("primary_sessions", "{:d}"), ("s13_supported_folds", "{:d}"), ("s13_sessions", "{:d}"), ("folds_median_targets", "{:.0f}"), ("folds_min_targets", "{:d}"), ("folds_max_targets", "{:d}")): addrv("fold_" + k, f"fold support {k}", f"fold_support.{k}", fmt)
for k, fmt in (("mean", "{:.3f}"), ("ci95_lo", "{:.3f}"), ("ci95_hi", "{:.3f}"), ("n_sessions", "{:d}")): addrv("e1s13_" + k, f"E1 in S13 sessions {k}", f"E1_in_S13_sessions.{k}", fmt)
for nm, pre in (("correct_and_incorrect", "benchci"), ("correct_only", "benchc")):
    for k, fmt in (("units", "{:d}"), ("ratio_of_means", "{:.2f}"), ("n_lower", "{:d}"), ("n_sig_lower", "{:d}"), ("n_sig_higher", "{:d}"), ("animal_ratio.mean", "{:.2f}"), ("animal_ratio.lo", "{:.2f}"), ("animal_ratio.hi", "{:.2f}")): addrv(f"{pre}_{k.replace('.', '_')}", f"same-trial benchmark {nm} {k}", f"benchmark_outcome.{nm}.{k}", fmt)

rsj = "respecified/respecified_summary.json"
def addrs(i, est, field, fmt): add(i, est, "p5i_respecified.py", rsj, field, fmt, "post hoc (review round 2)", "Results/Supplement")
tcj = "respecified/timing_check.json"
for k, fmt in (("delay_nonearly_min", "{:.3f}"), ("delay_nonearly_max", "{:.3f}"), ("baseline_start_min", "{:.2f}"), ("baseline_start_max", "{:.2f}"), ("pole_in_after_start_median", "{:.2f}"), ("pole_out_after_start_median", "{:.2f}")):
    add("tc_" + k, f"recorded timing {k}", "p5i_timing_check.py", tcj, k, fmt, "cohort rows", "Methods")
sij = "respecified/stored_interval_check.json"
for k, fmt in (("n_spikes", "{:,d}"), ("n_before_first_start", "{:d}"), ("n_beyond_5p50", "{:d}"), ("trials_for_cutoff", "{:,d}"), ("cutoff_min", "{:.2f}"), ("cutoff_p01", "{:.2f}"), ("cutoff_median", "{:.2f}"), ("cutoff_p95", "{:.2f}"), ("cutoff_max", "{:.2f}")):
    add("si_" + k.replace("_", "").replace("5p50", "beyond").lower(), f"stored spike interval {k}", "p5i_coverage_check.py", sij, k, fmt, "40 cohort files", "Methods")
addrs("rs_horizon", "stored spike interval (s after trial start)", "obs_horizon_s", "{:.2f}")
for vk, vn in (("fz", "frozen"), ("cv", "cover"), ("ts", "train_screen"), ("cs", "cover_train_screen"), ("cm", "cover_min_train_screen")):
    for k, fmt in (("E1_mean", "{:.3f}"), ("E1_ci95_lo", "{:.3f}"), ("E1_ci95_hi", "{:.3f}"), ("E1_ci90_lo", "{:.3f}"), ("E1_ci90_hi", "{:.3f}"), ("E1_p_signflip", "{:.2f}"), ("targets_scored", "{:,d}"), ("folds_e1", "{:d}"),
                   ("n_PL", "{:,d}"), ("n_PN", "{:,d}"), ("PN_auc_mean", "{:.3f}"), ("PN_animals_ge055", "{:d}"), ("D_PN_mean", "{:.3f}"), ("NC_mean", "{:.3f}"), ("NC_lo", "{:.3f}"), ("NC_hi", "{:.3f}"), ("loao_min", "{:.3f}"), ("loao_max", "{:.3f}"), ("E3_mean", "{:.3f}"), ("E3_lo", "{:.3f}"), ("E3_hi", "{:.3f}"), ("mean_units_per_session", "{:.1f}")):
        addrs(f"rs_{vk}_{k.replace('_', '').lower().replace('ge055', 'gesel').replace('e1', 'e').replace('e3', 'off')}", f"re-specified readout {vn} {k}", f"variants.{vn}.{k}", fmt)
for win, wk in (("W1", "w"), ("same_trial", "st")):
    for sset, sk in (("target_PL", "tpl"), ("target_PN", "tpn"), ("reference_train", "ref"), ("allN_performed", "alln"), ("light_performed", "lit")):
        addrs(f"cov_{wk}_{sk}_n", f"coverage {win} {sset} n", f"coverage.{win}.{sset}.all.n", "{:,d}"); addrs(f"cov_{wk}_{sk}_un", f"coverage {win} {sset} unobserved", f"coverage.{win}.{sset}.all.n_unobserved", "{:d}")
        addrs(f"cov_{wk}_{sk}_early", f"coverage {win} {sset} unobserved early-lick", f"coverage.{win}.{sset}.early_lick.n_unobserved", "{:d}")
addrs("cov_nc_un", "coverage NC window unobserved among targets", "coverage.NC.target_PL.all.n_unobserved", "{:d}")
for k, fmt in (("folds", "{:d}"), ("sessions", "{:d}"), ("targets", "{:,d}"), ("pooled.mean", "{:.3f}"), ("pooled.lo", "{:.3f}"), ("pooled.hi", "{:.3f}"), ("within_fold.mean", "{:.3f}"), ("within_fold.lo", "{:.3f}"), ("within_fold.hi", "{:.3f}")):
    addrs("samerow_" + k.replace(".", "_"), f"same-row comparison {k}", f"same_rows_S13.{k}", fmt)
for lab, lk in (("frozen_all38", "all"), ("frozen_e1_sessions", "ese")):
    for b in (5, 10, 20):
        addrs(f"bs_{lk}_b{('five', 'ten', 'twenty')[(5, 10, 20).index(b)]}_ivm", f"bootstrap {lab} block {b} IV mean", f"bootstrap.{lab}.b{b}.iv_mean", "{:.3f}")
        addrs(f"bs_{lk}_b{('five', 'ten', 'twenty')[(5, 10, 20).index(b)]}_ivse", f"bootstrap {lab} block {b} IV se", f"bootstrap.{lab}.b{b}.iv_se", "{:.3f}")
        addrs(f"bs_{lk}_b{('five', 'ten', 'twenty')[(5, 10, 20).index(b)]}_alo", f"bootstrap {lab} block {b} A4 lo", f"bootstrap.{lab}.b{b}.A4.lo", "{:.3f}")
        addrs(f"bs_{lk}_b{('five', 'ten', 'twenty')[(5, 10, 20).index(b)]}_ahi", f"bootstrap {lab} block {b} A4 hi", f"bootstrap.{lab}.b{b}.A4.hi", "{:.3f}")
addrs("bs_resp_ivm", "bootstrap re-specified IV mean", "bootstrap.respecified_all.b10.iv_mean", "{:.3f}"); addrs("bs_resp_ivse", "bootstrap re-specified IV se", "bootstrap.respecified_all.b10.iv_se", "{:.3f}")
for k, fmt in (("median", "{:.0f}"), ("q95", "{:.0f}"), ("max", "{:d}")): addrs("bs_span_" + k, f"span of ten scored targets {k}", f"bootstrap_span_scored_targets.{k}", fmt)
addrs("bs_reenter", "excluded-session re-entry draws", "excluded_sessions_reenter.draws_with_valid_contrast", "{:d}"); addrs("bs_ndraws", "bootstrap draws", "excluded_sessions_reenter.n_draws", "{:,d}")
for tk, tn in (("correct", "corr"), ("no_early", "noearly")):
    for k, fmt in (("sessions", "{:d}"), ("n_PL", "{:,d}"), ("n_PN", "{:,d}"), ("E1_mean", "{:.3f}"), ("E1_lo", "{:.3f}"), ("E1_hi", "{:.3f}"), ("PN_auc_mean", "{:.3f}"), ("PN_animals_ge055", "{:d}")):
        addrs(f"orq_{tn}_{k.replace('_', '').lower().replace('ge055', 'gesel').replace('e1', 'e')}", f"outcome-restricted readout {tk} {k}", f"outcome_restricted.{tk}.{k}", fmt)
for ek, en in (("cover_W1", "cov"), ("frozen_W1_correct_targets", "corr"), ("frozen_W1_no_early_targets", "noearly")):
    for k, fmt in (("diff.mean", "{:.2f}"), ("diff.lo", "{:.2f}"), ("diff.hi", "{:.2f}"), ("rel.mean", "{:.4f}"), ("rel.lo", "{:.4f}"), ("rel.hi", "{:.4f}")):
        addrs(f"e{en}_" + k.replace(".", ""), f"E4 {ek} {k}", f"E4.{ek}.{k}", fmt)
for vk, vn in (("cs", "cover_train_screen"), ("cm", "cover_min_train_screen")):
    for k, fmt in (("targets_dropped", "{:d}"), ("targets_added", "{:d}"), ("targets_shared", "{:,d}"), ("folds_new", "{:d}")):
        addrs(f"sup_{vk}_{k.replace('_', '')}", f"support vs frozen {vn} {k}", f"support_vs_frozen.{vn}.{k}", fmt)
for ek, en in (("frozen_w030_125", "fwa"), ("cover_w030_125", "cwa"), ("frozen_w0_06", "fea"), ("cover_w0_06", "cea")):
    for k, fmt in (("diff.mean", "{:.2f}"), ("diff.lo", "{:.2f}"), ("diff.hi", "{:.2f}")):
        addrs(f"e{en}_" + k.replace(".", ""), f"E4 {ek} {k}", f"E4.{ek}.{k}", fmt)
for k, fmt in (("ratio", "{:.2f}"), ("n_lower", "{:d}"), ("animal_ratio.mean", "{:.2f}"), ("animal_ratio.lo", "{:.2f}"), ("animal_ratio.hi", "{:.2f}")): addrs("bmcov_" + k.replace(".", "").replace("_", ""), f"benchmark with coverage rule {k}", f"benchmark_cover.cover.{k}", fmt)

# ---------------- register + emit ----------------
paper = pathlib.Path(PAPER); rows = []
for i, est, script, f, field, fmt, n, loc in S:
    out = paper / "results" / f
    assert out.exists(), out
    rows.append({"claim_id": i, "estimand": est, "dataset_version": DV, "script": "src/" + script, "run_id": RUN, "output_file": "results/" + f, "output_field": field, "fmt": fmt, "n": n, "manuscript_location": loc,
                 "output_sha256_at_registration": rr.sha256_file(out), "registered_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")})
rr.save(paper, rows)
class A: paper_dir = PAPER
assert rr.cmd_emit(A) == 0
nt = paper / "manuscript" / "numbers.tex"; txt = nt.read_text(encoding="utf-8")
txt = re.sub(r"(\\newcommand\{\\Num[A-Za-z]+\}\{)-(\d)", r"\1$-$\2", txt); nt.write_text(txt, encoding="utf-8")
with open(nt, "a", encoding="utf-8") as fh: fh.write("\\newcommand{\\NumRegisteredClaims}{%d}  %% number of registered quantities\n" % len(rows))
print(len(rows), "claims registered;", "check:", rr.cmd_check(A))
