"""Synthetic signal injection (plan section 7). Synthetic detectability of a loss of instruction separation for the frozen primary readout and the animal-level procedure.
Not a power calculation of the original design and not evidence about carryover. Usage: python -I src/inv_inject.py"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy import stats
import inv_core as ic
MIN_CELL = 3; PERM_BLOCK = 20; N_DRAW = 2000
GRID = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]
OUT = os.path.join(ic.P5, "investigation", "results", "injection"); os.makedirs(OUT, exist_ok=True)
S = pd.read_csv(os.path.join(ic.P5, "results", "endpoint", "scores_primary.tsv.gz"), sep="\t")
S = S.sort_values(["session", "pos"]).reset_index(drop=True)
P = {}
for s, g in S.groupby("session", sort=True):
    P[s] = dict(subj=g.subject_id.iloc[0], cls=(g.hist_class.values == "PL").astype(int), ins=(g.instr.values == "R").astype(int), sc=g.s_scaled.values.copy())
animals = sorted(set(d["subj"] for d in P.values()))

def contrast(cls, ins, sc):
    n = {}; m = {}
    for c in (0, 1):
        for i in (0, 1):
            msk = (cls == c) & (ins == i); k = int(msk.sum())
            if k < MIN_CELL: return None
            n[(c, i)] = k; m[(c, i)] = sc[msk].mean()
    return (m[(1, 1)] - m[(1, 0)]) - (m[(0, 1)] - m[(0, 0)]), 1.0 / sum(1.0 / v for v in n.values())

def cohort(Q):
    """Q: dict session -> (cls, ins, sc). Returns animal deltas (dict) and cohort summary."""
    by = {}
    for s, (cls, ins, sc) in Q.items():
        r = contrast(cls, ins, sc)
        if r is not None: by.setdefault(P[s]["subj"], []).append(r)
    a = {k: float(np.average([x[0] for x in v], weights=[x[1] for x in v])) for k, v in by.items()}
    v = np.array(list(a.values())); n = len(v)
    if n < 5: return a, None                                  # protocol G4: at least 5 animals
    m = v.mean(); se = v.std(ddof=1) / np.sqrt(n)
    t95, t90 = stats.t.ppf(0.975, n - 1), stats.t.ppf(0.95, n - 1)
    return a, dict(mean=m, half95=t95 * se, lo95=m - t95 * se, hi95=m + t95 * se, lo90=m - t90 * se, hi90=m + t90 * se, n=n)

def inject(cls, ins, sc, delta):
    """loss of instruction separation of size delta in previous-light targets: R scores -delta/2, L scores +delta/2"""
    return sc + cls * np.where(ins == 1, -delta / 2, delta / 2)

# ---- unit test of exactness: with the realised labels, the injected cohort mean shifts by exactly -delta
base_a, base = cohort({s: (d["cls"], d["ins"], d["sc"]) for s, d in P.items()})
chk = []
for dlt in GRID:
    _, c = cohort({s: (d["cls"], d["ins"], inject(d["cls"], d["ins"], d["sc"], dlt)) for s, d in P.items()})
    chk.append(dict(delta=dlt, shift=float(c["mean"] - base["mean"]), expected=-dlt, abs_err=float(abs(c["mean"] - base["mean"] + dlt))))
print("exactness check (realised labels):", [round(x["abs_err"], 12) for x in chk])
assert max(x["abs_err"] for x in chk) < 1e-9
json.dump(dict(observed_cohort_mean=float(base["mean"]), observed_half95=float(base["half95"]), n_animals=int(base["n"]), exactness=chk), open(os.path.join(OUT, "exactness_check.json"), "w"), indent=1)

# ---- synthetic datasets: labels permuted within blocks of 20 consecutive scored targets, then injection
rng = np.random.default_rng(ic.seed_seq("inject", 1))
res = {d: [] for d in GRID}; t0 = time.time()
for b in range(N_DRAW):
    Qc = {}
    for s, d in P.items():
        cl = d["cls"].copy()
        for k in range(0, len(cl), PERM_BLOCK): cl[k:k + PERM_BLOCK] = rng.permutation(cl[k:k + PERM_BLOCK])
        Qc[s] = cl
    for dlt in GRID:
        _, c = cohort({s: (Qc[s], d["ins"], inject(Qc[s], d["ins"], d["sc"], dlt)) for s, d in P.items()})
        if c is None: continue
        res[dlt].append((c["mean"], c["half95"], c["lo95"] > 0 or c["hi95"] < 0, c["lo90"] > -0.10 and c["hi90"] < 0.10, c["hi95"] < 0))
print(f"{time.time()-t0:.0f}s")
rows = []
for dlt in GRID:
    a = np.array(res[dlt], float)
    rows.append(dict(delta=dlt, rel_to_separation=dlt / 0.139, n_draws=len(a), mean_estimate=a[:, 0].mean(), sd_estimate=a[:, 0].std(ddof=1), mean_half95=a[:, 1].mean(),
                     p_ci95_excludes_zero=a[:, 2].mean(), p_excludes_zero_in_loss_direction=a[:, 4].mean(), p_equivalence_90_in_pm010=a[:, 3].mean()))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "injection_summary.tsv"), sep="\t", index=False)
print(R.round(4).to_string())
# smallest delta with detectability >= 0.80 by linear interpolation on the grid
x, y = R.delta.values, R.p_ci95_excludes_zero.values
d80 = None
for i in range(1, len(x)):
    if y[i - 1] < 0.80 <= y[i]: d80 = float(x[i - 1] + (0.80 - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1])); break
json.dump(dict(delta_detectability_80=d80, grid=GRID, n_draws=N_DRAW, seed_stream="SeedSequence([20261217, crc32('inject'), 1])", block=PERM_BLOCK,
               separation_reference=0.139, note="synthetic detectability under stated assumptions; not a power estimate of the original design"), open(os.path.join(OUT, "injection_meta.json"), "w"), indent=1)
print("smallest delta with synthetic detectability >= 0.80 (interpolated):", d80)
