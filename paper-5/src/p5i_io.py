"""Read-only NWB loaders for DANDI:000009 (Guo et al. extracellular files). No derived quantity is computed here."""
import sys, os, glob, h5py, numpy as np, pandas as pd
import os
RAW = os.environ.get("P5I_RAW", "../data/DANDI_000009_v0.220126.1903")  # directory with the 137 extracellular .nwb files (set P5I_RAW)

def _s(x):
    if isinstance(x, bytes): return x.decode("utf-8")
    if isinstance(x, np.ndarray) and x.shape == (): return _s(x[()])
    return str(x)

def list_files():
    fs = sorted(glob.glob(RAW + "/*/*.nwb"))
    if not fs: raise FileNotFoundError(f"no .nwb files found under {RAW}/<subject folder>/ (set P5I_RAW to the directory that holds one folder per subject)")
    return fs

def read_trials(f):
    g = f["intervals/trials"]
    d = {}
    for k in g.keys():
        v = g[k]
        if isinstance(v, h5py.Dataset) and v.ndim == 1 and v.shape[0] == g["id"].shape[0]:
            a = v[()]
            d[k] = np.array([_s(x) for x in a], dtype=object) if a.dtype == object else a
    return pd.DataFrame(d)

def read_meta(f):
    m = {}
    m["subject_id"] = _s(f["general/subject/subject_id"][()])
    m["genotype"] = _s(f["general/subject/genotype"][()])
    m["sex"] = _s(f["general/subject/sex"][()])
    m["session_start_time"] = _s(f["session_start_time"][()])
    m["identifier"] = _s(f["identifier"][()])
    m["related_publications"] = ";".join(_s(x) for x in f["general/related_publications"][()])
    m["experiment_description"] = _s(f["general/experiment_description"][()])
    eg = f["general/extracellular_ephys/electrodes/location"][()]
    m["electrode_locations"] = ";".join(sorted(set(_s(x) for x in eg)))
    sites = {}
    if "general/optogenetics" in f:
        for k, g in f["general/optogenetics"].items():
            sites[k] = dict(location=_s(g["location"][()]), wavelength=float(g["excitation_lambda"][()]),
                            description=_s(g["description"][()]))
    m["opto_sites"] = sites
    return m

def read_units(f):
    u = f["units"]
    n = u["id"].shape[0]
    idx = u["spike_times_index"][()]
    st = u["spike_times"][()]
    spikes = np.split(st, idx[:-1]) if n > 0 else []
    spikes = [np.asarray(s) for s in spikes]
    cols = {}
    for k in ("id", "cell_type", "unit_x", "unit_y", "unit_z", "electrodes"):
        if k in u: 
            a = u[k][()]
            cols[k] = np.array([_s(x) for x in a], dtype=object) if a.dtype == object else a
    wf = u["waveform_mean"][()] if "waveform_mean" in u else None
    return pd.DataFrame(cols), spikes, wf
