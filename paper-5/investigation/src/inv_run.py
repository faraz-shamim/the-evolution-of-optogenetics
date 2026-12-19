"""Run the exploratory decoding analyses of the plan. Usage: python -I src/inv_run.py <cohort: thal|alm> <mode: main|choice|size> [window ...]
main   : nine windows x D0,D1,D2 (sections 2, 3, 6)          -> results/decoding/pred_<cohort>_main_<win>.tsv.gz
choice : nine windows, instruction- and choice-trained decoders on correct/incorrect trials only (section 5) -> pred_<cohort>_choice_<train>_<win>
size   : W1, SMP_ALL, DLY_ALL; m = 3, 5, 8; 20 draws per fold (section 4) -> pred_<cohort>_size_<m>_<win>"""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import inv_core as ic
cohort, mode = sys.argv[1], sys.argv[2]
wins = sys.argv[3:] or (ic.WINDOW_ORDER if mode != "size" else ["W1", "SMP_ALL", "DLY_ALL"])
OUT = os.path.join(ic.P5, "investigation", "results", "decoding"); os.makedirs(OUT, exist_ok=True)
sessions = ic.thalamic_sessions() if cohort == "thal" else ic.alm_sessions()
loader = ic.load_thalamic if cohort == "thal" else ic.load_alm
only_pn = cohort == "alm"
jobs = []
if mode == "main": jobs = [dict(tag="main", kw={})]
elif mode == "choice": jobs = [dict(tag=f"choice_{lab}", kw=dict(train_label=lab, restrict_resp=True)) for lab in ("instr", "choice")]
elif mode == "size": jobs = [dict(tag=f"size_{m}", kw=dict(subsample=m, reps=20)) for m in (3, 5, 8)]
for job in jobs:
    for w in wins:
        t0 = time.time(); P, D = [], []
        for s in sessions:
            df, dg = ic.decode_session(loader(s), s, w, only_pn=only_pn, **job["kw"])
            dg["n_pred"] = len(df); dg["subject_id"] = s.split("_")[0].replace("sub-", "")
            if len(df): P.append(df)
            D.append(dg)
        P = pd.concat(P, ignore_index=True) if P else pd.DataFrame()
        P.to_csv(os.path.join(OUT, f"pred_{cohort}_{job['tag']}_{w}.tsv.gz"), sep="\t", index=False)
        Dd = pd.DataFrame([{k: (json.dumps(v) if isinstance(v, list) else v) for k, v in d.items()} for d in D])
        Dd.to_csv(os.path.join(OUT, f"diag_{cohort}_{job['tag']}_{w}.tsv"), sep="\t", index=False)
        print(f"{cohort} {job['tag']} {w}: {len(P)} rows, sessions with predictions {P.session.nunique() if len(P) else 0}, {time.time()-t0:.0f}s", flush=True)
