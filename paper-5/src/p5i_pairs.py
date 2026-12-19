"""Stage 0: trial status, active segment, valid history triples and counts. No spike data are read.
Implements protocol v1 sections 3-4.  Run: python -I src/p5i_pairs.py
Writes results/pairs/{trials_status.tsv.gz, pairs.tsv, pair_counts_by_animal.tsv, pair_counts_by_session.tsv, stage0_summary.json}"""
import sys, os, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from p5i_config import *

OUT = os.path.join(HERE, "..", "results", "pairs"); os.makedirs(OUT, exist_ok=True)
files = pd.read_csv(os.path.join(HERE, "..", "results", "inventory", "files.tsv"), sep="\t")
trials = pd.read_csv(os.path.join(HERE, "..", "results", "inventory", "trials_long.tsv.gz"), sep="\t", low_memory=False)

coh = files[(files.rec_region == COHORT["rec_region"]) & (files.rec_hemisphere == COHORT["rec_hemisphere"]) &
            (files.stim_region == COHORT["stim_region"]) & (files.stim_hemisphere == COHORT["stim_hemisphere"]) &
            (files.genotype == COHORT["genotype"])]
sess = coh.session.tolist()
t = trials[trials.session.isin(sess)].copy().sort_values(["session", "pos"]).reset_index(drop=True)

def status_row(sp, pw, per, gx, gy, good):
    if sp == 0: return "N"
    if (sp == 1 and abs(pw - LIGHT["power"]) < 1e-9 and per == LIGHT["period"] and abs(gx - LIGHT["gx"]) < 1e-6
            and abs(gy - LIGHT["gy"]) < 1e-6 and good == 1): return "L"
    return "O"
t["status"] = [status_row(*r) for r in zip(t.stim_present, t.photo_stim_power, t.photo_stim_period,
                                           t.photo_loc_galvo_x, t.photo_loc_galvo_y, t.is_good)]
t["performed"] = (t.is_good == 1) & t.type.isin(["lick left", "lick right"]) & np.isfinite(t.pole_out_time)
first = t[t.performed].groupby("session").pos.min().rename("first_perf")
last = t[t.performed].groupby("session").pos.max().rename("last_perf")
t = t.join(first, on="session").join(last, on="session")
t["active"] = (t.pos >= t.first_perf) & (t.pos <= t.last_perf)
t["instr"] = np.where(t.type == "lick right", "R", np.where(t.type == "lick left", "L", ""))

# shifts within session
g = t.groupby("session", sort=False)
for k in (1, 2):
    t[f"status_m{k}"] = g.status.shift(k)
    t[f"perf_m{k}"] = g.performed.shift(k)
    t[f"act_m{k}"] = g.active.shift(k)
    t[f"id_m{k}"] = g.id.shift(k)
    t[f"start_m{k}"] = g.start_time.shift(k)
    t[f"instr_m{k}"] = g.instr.shift(k)
    t[f"resp_m{k}"] = g.response.shift(k)
t["d1"] = t.start_time - t.start_m1       # start-to-start t-1 -> t
t["d2"] = t.start_m1 - t.start_m2          # t-2 -> t-1

consec = (t.id - t.id_m1 == 1) & (t.id_m1 - t.id_m2 == 1)
base = (t.status == "N") & t.performed & t.active & (t.act_m1 == True) & (t.act_m2 == True) & (t.perf_m1 == True) & (t.perf_m2 == True) & consec
interval_ok = (t.d1 <= MAX_START_TO_START) & (t.d2 <= MAX_START_TO_START)
t["hist_class"] = ""
ok = base & interval_ok
t.loc[ok & (t.status_m2 == "N") & (t.status_m1 == "L"), "hist_class"] = "PL"
t.loc[ok & (t.status_m2 == "N") & (t.status_m1 == "N"), "hist_class"] = "PN"
# drop reasons (ordered) for targets that are performed no-light active trials
reason = pd.Series("eligible", index=t.index)
cand = (t.status == "N") & t.performed & t.active
reason[~cand] = "not_target"
r = cand.copy()
def mark(mask, label):
    global r
    m = r & ~mask
    reason[m] = label; r = r & mask
mark(t.act_m1.fillna(False).astype(bool) & t.act_m2.fillna(False).astype(bool), "history_outside_active")
mark(consec.fillna(False), "id_gap")
mark(t.perf_m1.fillna(False).astype(bool) & t.perf_m2.fillna(False).astype(bool), "history_not_performed")
mark(interval_ok.fillna(False), "interval_gt_30s")
mark((t.status_m1 != "O") & (t.status_m2 != "O"), "other_light_in_history")
mark(t.status_m2 == "N", "second_previous_light")
t["drop_reason"] = reason
t.loc[t.drop_reason == "eligible", "drop_reason"] = np.where(t.loc[t.drop_reason == "eligible", "hist_class"] != "", "eligible", "other")
t.to_csv(os.path.join(OUT, "trials_status.tsv.gz"), sep="\t", index=False)

P = t[t.hist_class != ""].copy()
P = P.rename(columns={"status_m1": "prev_status", "status_m2": "prev2_status"})
cols = ["session", "subject_id", "pos", "id", "hist_class", "instr", "instr_m1", "response", "resp_m1", "start_time", "pole_in_time", "pole_out_time",
        "cue_start_time", "d1", "d2", "photo_stim_power"]
P[cols].to_csv(os.path.join(OUT, "pairs.tsv"), sep="\t", index=False)

cnt = (P.groupby(["subject_id", "session", "hist_class", "instr"]).size().unstack(["hist_class", "instr"]).fillna(0).astype(int))
cnt.columns = [f"{a}_{b}" for a, b in cnt.columns]
cnt.to_csv(os.path.join(OUT, "pair_counts_by_session.tsv"), sep="\t")
ca = P.groupby(["subject_id", "hist_class"]).size().unstack().fillna(0).astype(int)
ca["sessions"] = P.groupby("subject_id").session.nunique()
ca.to_csv(os.path.join(OUT, "pair_counts_by_animal.tsv"), sep="\t")
dr = t[cand].groupby("drop_reason").size()
summary = dict(sessions=len(sess), animals=int(t.subject_id.nunique()), rows=int(len(t)), performed_active_rows=int((t.performed & t.active).sum()),
               status_counts=t.status.value_counts().to_dict(), targets_noLight_performed_active=int(cand.sum()),
               drop_reasons=dr.to_dict(), pairs_PL=int((P.hist_class == "PL").sum()), pairs_PN=int((P.hist_class == "PN").sum()),
               interior_nonperforming_rows=int((t.active & ~t.performed).sum()),
               rows_outside_active=int((~t.active).sum()),
               consecutive_L_pairs=int(((t.status == "L") & (t.status_m1 == "L")).sum()),
               L_followed_by_performed=int(((t.status_m1 == "L") & t.performed).sum()), L_total_with_successor=int((t.status_m1 == "L").sum()))
json.dump(summary, open(os.path.join(OUT, "stage0_summary.json"), "w"), indent=1)
print(json.dumps(summary, indent=1))
pd.set_option("display.width", 200)
print(ca.to_string())
# balance diagnostics (pre-light covariates)
P["frac_pos"] = P.pos / P.groupby("session").pos.transform("max")
print(P.groupby("hist_class").agg(frac_pos=("frac_pos", "mean"), pole_out=("pole_out_time", "size")).to_string())
print("instruction R share by class:", P.groupby("hist_class").instr.apply(lambda s: (s == "R").mean()).round(3).to_dict())
print("prev-trial instruction R share by class:", P.groupby("hist_class").instr_m1.apply(lambda s: (s == "R").mean()).round(3).to_dict())
print("prev outcome by class (post-light, diagnostic):"); print(pd.crosstab(P.hist_class, P.resp_m1, normalize="index").round(3).to_string())
print("target outcome by class:"); print(pd.crosstab(P.hist_class, P.response, normalize="index").round(3).to_string())
print("d1 start-to-start by class:", P.groupby("hist_class").d1.median().round(2).to_dict())
