"""Compare the results of a clean re-run with the saved results. Usage: python -I src/p5i_compare_runs.py <saved_results_dir> <rerun_results_dir> [tolerance]
Compares every .tsv/.tsv.gz/.json/.npz present in the saved directory (numeric tolerance for floats; exact for text); writes a summary to stdout.
Exit code 1 if any file is missing or differs; exit code 2 if a directory is absent or the saved directory holds no comparable file. Run it after the full chain (analysis, figures, register, tables), so that outputs of those later steps exist."""
import os, sys, json
import numpy as np, pandas as pd
a_dir, b_dir = sys.argv[1], sys.argv[2]; tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
for _d, _nm in ((a_dir, "saved"), (b_dir, "rerun")):
    if not os.path.isdir(_d): print(f"ERROR: {_nm} results directory not found: {_d}"); sys.exit(2)
def cmp_json(x, y, path=""):
    if isinstance(x, dict):
        if set(x) != set(y): return [f"{path}: keys differ"]
        return [d for k in x for d in cmp_json(x[k], y[k], f"{path}.{k}")]
    if isinstance(x, list):
        if len(x) != len(y): return [f"{path}: length differ"]
        return [d for i, (u, v) in enumerate(zip(x, y)) for d in cmp_json(u, v, f"{path}[{i}]")]
    if isinstance(x, float) or isinstance(y, float):
        try: return [] if (np.isnan(x) and np.isnan(y)) or abs(x - y) <= tol * max(1, abs(x)) else [f"{path}: {x} vs {y}"]
        except TypeError: return [f"{path}: {x} vs {y}"]
    return [] if x == y else [f"{path}: {x} vs {y}"]
n = bad = 0; skip = {"derived_numbers.json", "result_registry.tsv"}
for r, ds, fs in os.walk(a_dir):
    for f in sorted(fs):
        if f in skip or not f.endswith((".tsv", ".tsv.gz", ".json", ".npz")): continue
        pa = os.path.join(r, f); pb = os.path.join(b_dir, os.path.relpath(pa, a_dir)); n += 1
        if not os.path.exists(pb): print("MISSING", os.path.relpath(pa, a_dir)); bad += 1; continue
        if f.endswith(".json"): d = cmp_json(json.load(open(pa, encoding="utf-8")), json.load(open(pb, encoding="utf-8")))
        elif f.endswith(".npz"):
            A, B = np.load(pa), np.load(pb); d = [k for k in A.files if k not in B.files or not np.allclose(A[k], B[k], rtol=tol, atol=tol, equal_nan=True)]
        else:
            A, B = pd.read_csv(pa, sep="\t", low_memory=False), pd.read_csv(pb, sep="\t", low_memory=False)
            if A.shape != B.shape or list(A.columns) != list(B.columns): d = ["shape/columns differ"]
            else:
                d = []
                for c in A.columns:
                    if pd.api.types.is_numeric_dtype(A[c]) and pd.api.types.is_numeric_dtype(B[c]):
                        if not np.allclose(A[c].astype(float), B[c].astype(float), rtol=tol, atol=tol, equal_nan=True): d.append(c)
                    elif not A[c].astype(str).equals(B[c].astype(str)): d.append(c)
        if d: bad += 1; print("DIFF", os.path.relpath(pa, a_dir), d[:3])
if n == 0: print(f"ERROR: no .tsv/.tsv.gz/.json/.npz files found in the saved results directory {a_dir}; nothing was compared"); sys.exit(2)
print(f"{n} result files compared, {bad} differ or are missing (tolerance {tol})")
sys.exit(1 if bad else 0)
