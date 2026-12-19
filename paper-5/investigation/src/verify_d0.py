"""Verification before any comparison (plan section 2): D0 of the new code must reproduce the saved coverage-aware, training-only readout to 1e-9."""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
ref = pd.read_csv(os.path.join(ic.P5, "results", "respecified", "scores_cover_train_screen.tsv.gz"), sep="\t")
t0 = time.time(); out = []
for s in ic.thalamic_sessions():
    df, dg = ic.decode_session(ic.load_thalamic(s), s, "W1", decoders=("D0",))
    out.append(df)
new = pd.concat(out, ignore_index=True)
print("new rows", len(new), "ref rows", len(ref), f"{time.time()-t0:.0f}s")
m = new.merge(ref[["session", "pos", "s_scaled", "s_raw", "instr"]], on=["session", "pos"], how="outer", indicator=True, suffixes=("", "_ref"))
print(m._merge.value_counts().to_dict())
b = m[m._merge == "both"]
print("max |score - s_scaled|:", float(np.abs(b.score - b.s_scaled).max()), " max |s_raw diff|:", float(np.abs(b.s_raw - b.s_raw_ref).max()), "instr mismatches:", int((b.instr != b.instr_ref).sum()))
res = dict(n_new=int(len(new)), n_ref=int(len(ref)), n_both=int(len(b)), only_new=int((m._merge == "left_only").sum()), only_ref=int((m._merge == "right_only").sum()),
           max_abs_diff_scaled=float(np.abs(b.score - b.s_scaled).max()), max_abs_diff_raw=float(np.abs(b.s_raw - b.s_raw_ref).max()))
os.makedirs(os.path.join(ic.P5, "investigation", "results", "verification"), exist_ok=True)
json.dump(res, open(os.path.join(ic.P5, "investigation", "results", "verification", "d0_reproduction.json"), "w"), indent=1)
