"""Cohort inventory of DANDI:000009 (v0.220126.1903) extracellular files. Descriptive only: no spike-based quantity is computed.
Writes results/inventory/{files.tsv,trials_long.tsv.gz,units.tsv}.   Run: python -I src/p5i_inventory.py"""
import sys, os, re, json, hashlib
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, h5py, p5i_io as io
OUT = os.path.join(HERE, "..", "results", "inventory"); os.makedirs(OUT, exist_ok=True)

def parse_loc(s):
    d = {}
    for part in s.split(";"):
        if ":" in part:
            k, v = part.split(":", 1); d[k.strip()] = v.strip()
    return d

rows, trials_all, units_all = [], [], []
for fn in io.list_files():
    base = os.path.basename(fn)
    with h5py.File(fn, "r") as f:
        t = io.read_trials(f); m = io.read_meta(f); u, spikes, wf = io.read_units(f)
    t = t.sort_values("start_time", kind="stable").reset_index(drop=True) if not np.all(np.diff(t.start_time.values) >= 0) else t
    sid = m["subject_id"]; sess = base.replace(".nwb", "")
    el = parse_loc(m["electrode_locations"])
    site = list(m["opto_sites"].items())
    site_name = ";".join(k for k, _ in site); site_loc = ";".join(v["location"] for _, v in site); wl = ";".join(str(v["wavelength"]) for _, v in site)
    site_d = parse_loc(site[0][1]["location"]) if site else {}
    ids = t["id"].values
    dd = np.diff(ids)
    sp = t.stim_present.values; pw = t.photo_stim_power.values
    consec = int(np.sum((sp[:-1] == 1) & (sp[1:] == 1)))
    gx = t.photo_loc_galvo_x.values; gy = t.photo_loc_galvo_y.values
    lit = (sp == 1) & (pw > 0)
    coords = pd.Series(list(zip(np.round(gx[lit], 2), np.round(gy[lit], 2)))).value_counts().to_dict() if lit.any() else {}
    rows.append(dict(
        file=base, session=sess, subject_id=sid, genotype=m["genotype"], sex=m["sex"], session_start=m["session_start_time"],
        rec_region=el.get("brain_region"), rec_subregion=el.get("brain_subregion"), rec_hemisphere=el.get("hemisphere"),
        rec_ap=el.get("coordinate_ap"), rec_ml=el.get("coordinate_ml"), rec_dv=el.get("coordinate_dv"), rec_ref=el.get("coordinate_ref"),
        electrode_location_raw=m["electrode_locations"][:300],
        opto_sites=site_name, opto_site_location_raw=site_loc[:300], opto_wavelength=wl,
        stim_region=site_d.get("brain_region"), stim_hemisphere=site_d.get("hemisphere"), stim_ap=site_d.get("coordinate_ap"), stim_ml=site_d.get("coordinate_ml"),
        n_units=len(u), n_wide=int((u.cell_type == "Wide width spiking").sum()), n_narrow=int((u.cell_type == "Narrow width spiking").sum()),
        n_undetermined=int((u.cell_type == "Cannot be determined").sum()),
        n_rows=len(t), n_good=int((t.is_good == 1).sum()), n_nonperf=int((t.type == "non-performing").sum()),
        n_left=int((t.type == "lick left").sum()), n_right=int((t.type == "lick right").sum()),
        n_correct=int((t.response == "correct").sum()), n_incorrect=int((t.response == "incorrect").sum()),
        n_early=int((t.response == "early lick").sum()), n_noresp=int((t.response == "no response").sum()),
        n_flag=int((sp == 1).sum()), n_flag_power0=int(((sp == 1) & (pw == 0)).sum()), n_flag_sample=int(((sp == 1) & (t.photo_stim_period.values == "sample")).sum()),
        n_light=int(lit.sum()), power_values=json.dumps({str(k): int(v) for k, v in pd.Series(pw[lit]).value_counts().items()}),
        light_coords=json.dumps({str(k): int(v) for k, v in coords.items()}),
        ids_contiguous=bool(np.all(dd == 1)), id_gaps=int(np.sum(dd != 1)), id_start=int(ids[0]), start_monotone=bool(np.all(np.diff(t.start_time.values) > 0)),
        stop_eq_next_start=bool(np.allclose(t.stop_time.values[:-1], t.start_time.values[1:], atol=1e-6)),
        consecutive_flag_pairs=consec, n_noflag_after_flag=int(np.sum((sp[:-1] == 1) & (sp[1:] == 0))),
        n_pole_out_finite=int(np.isfinite(t.pole_out_time.values).sum()), n_cue_finite=int(np.isfinite(t.cue_start_time.values).sum()),
        has_icephys_like=False))
    t.insert(0, "session", sess); t.insert(1, "subject_id", sid); t["pos"] = np.arange(len(t))
    trials_all.append(t)
    uu = u.copy(); uu.insert(0, "session", sess); uu["n_spikes"] = [len(s) for s in spikes]
    units_all.append(uu)
files = pd.DataFrame(rows)
files.to_csv(os.path.join(OUT, "files.tsv"), sep="\t", index=False)
pd.concat(trials_all).to_csv(os.path.join(OUT, "trials_long.tsv.gz"), sep="\t", index=False)
pd.concat(units_all).to_csv(os.path.join(OUT, "units.tsv"), sep="\t", index=False)
print(len(files), "files;", files.subject_id.nunique(), "subjects;", int(files.n_units.sum()), "units;", int(files.n_rows.sum()), "trial rows")
print("genotypes:", files.groupby("genotype").subject_id.nunique().to_dict())
print(files.groupby(["rec_region", "rec_hemisphere"]).agg(files=("file", "count"), subj=("subject_id", "nunique"), units=("n_units", "sum")).to_string())
print("stim sites:", files.groupby(["stim_region", "stim_hemisphere", "stim_ap", "stim_ml"], dropna=False).agg(files=("file", "count"), subj=("subject_id", "nunique")).to_string())
print("ids contiguous in", int(files.ids_contiguous.sum()), "files; stop==next start in", int(files.stop_eq_next_start.sum()), "; start monotone", int(files.start_monotone.sum()), "; consecutive flagged pairs total", int(files.consecutive_flag_pairs.sum()))
print("power sets:", files.power_values.value_counts().head(10).to_string())
print("light coords:", files.light_coords.value_counts().head(10).to_string())
