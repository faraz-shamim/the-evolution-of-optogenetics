"""Where are spikes stored? For every cohort file, the offset of each spike from the latest recorded trial start at or before it.
Establishes the stored-spike interval used by the coverage rule (OBS_HORIZON in p5i_config.py). Reads the NWB files read-only.
Run: python -I src/p5i_coverage_check.py"""
import os, sys, json
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, h5py
import p5i_io as io
OUT = os.path.join(HERE, "..", "results", "respecified"); os.makedirs(OUT, exist_ok=True)
t = pd.read_csv(os.path.join(HERE, "..", "results", "pairs", "trials_status.tsv.gz"), sep="\t", low_memory=False)
fs = io.list_files()
rows, last_off, hist_edges = [], [], np.arange(0.0, 7.01, 0.25); hist = np.zeros(len(hist_edges) - 1)
for s in sorted(t.session.unique()):
    fn = [x for x in fs if s in x][0]
    with h5py.File(fn, "r") as f:
        u, sp, wf = io.read_units(f); tr = io.read_trials(f)
    st = np.sort(tr.start_time.values)
    allsp = np.sort(np.concatenate(sp))
    idx = np.searchsorted(st, allsp, side="right") - 1
    before = int((idx < 0).sum()); ok = idx >= 0
    off = allsp[ok] - st[idx[ok]]
    hist += np.histogram(off, bins=hist_edges)[0]
    # trial-wise last stored spike (trials with at least 200 spikes in the first 6 s, so the last spike lies within a few ms of the stored end)
    for k, a0 in enumerate(st):
        lo = np.searchsorted(allsp, a0); hi = np.searchsorted(allsp, min(a0 + 6.0, st[k + 1] if k + 1 < len(st) else np.inf))
        if hi - lo >= 200: last_off.append(float(allsp[hi - 1] - a0))
    rows.append(dict(session=s, n_spikes=int(len(allsp)), n_before_first_start=before, n_beyond_5p50=int((off > 5.50).sum()), p999_offset=float(np.quantile(off, 0.999)), p9999_offset=float(np.quantile(off, 0.9999)),
                     trials_with_spikes_beyond=int(len(np.unique(idx[ok][off > 5.50])))))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "stored_interval_by_session.tsv"), sep="\t", index=False)
summ = dict(n_sessions=int(len(R)), n_spikes=int(R.n_spikes.sum()), n_before_first_start=int(R.n_before_first_start.sum()), n_beyond_5p50=int(R.n_beyond_5p50.sum()),
            share_beyond_5p50=float(R.n_beyond_5p50.sum() / R.n_spikes.sum()), sessions_with_any_beyond=int((R.n_beyond_5p50 > 0).sum()),
            p999_min=float(R.p999_offset.min()), p999_max=float(R.p999_offset.max()), p9999_min=float(R.p9999_offset.min()), p9999_median=float(R.p9999_offset.median()),
            density_bins_start=[float(x) for x in hist_edges[:-1]], spikes_per_bin=[int(x) for x in hist])
lo_ = np.array(last_off)
summ.update(trials_for_cutoff=int(len(lo_)), cutoff_min=float(lo_.min()), cutoff_p01=float(np.quantile(lo_, 0.01)), cutoff_median=float(np.median(lo_)), cutoff_p95=float(np.quantile(lo_, 0.95)), cutoff_max=float(lo_.max()))
json.dump(summ, open(os.path.join(OUT, "stored_interval_check.json"), "w"), indent=1)
print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in summ.items() if not k.endswith(("bins_start", "per_bin"))})
print(dict(zip([f"{x:.2f}" for x in hist_edges[:-1]], hist.astype(int))))
