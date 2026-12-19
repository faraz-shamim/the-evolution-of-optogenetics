"""Like-for-like check of the moving-block bootstrap limits of Table 1 and Supplementary Table S7, and their Monte Carlo variation.
Reads saved scores only (no raw files); writes results/bootstrap_mc/. Run: python -I src/p5i_bootstrap_mc.py

1. The per-animal limits of Table 1 (results/endpoint/primary_animal_bootstrap.tsv) are regenerated with the random stream and the session population
   that produced them: stream default_rng(SEED), all scored sessions of results/endpoint/scores_primary.tsv.gz, blocks of 10, 2,000 draws.
2. The limits of the two block-10 columns of Table S7 (results/respecified/bootstrap_sensitivity.tsv) are regenerated with their own streams
   (SEED+110, all scored sessions; SEED+160, the sessions of the contrast) from results/respecified/scores_frozen.tsv.gz.
3. The saved scores of the two files are compared (they must be identical for the populations to be the same).
4. Monte Carlo variation: the same population and block length are resampled with R further independent streams, 2,000 draws each, and once with
   a large number of draws, to give the limits to which the 2,000-draw limits converge.
Nothing here changes a result of the manuscript; it documents how far two limits of the same population can differ by chance of the draws."""
import os, sys, json, time
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from p5i_config import SEED, N_BOOT, BOOT_BLOCK
import p5i_stageB as B

R = lambda p: os.path.join(HERE, "..", "results", p)
OUT = R("bootstrap_mc"); os.makedirs(OUT, exist_ok=True)
REPS, BIG = 40, 20000
t0 = time.time()

S_prim = pd.read_csv(R("endpoint/scores_primary.tsv.gz"), sep="\t")
S_froz = pd.read_csv(R("respecified/scores_frozen.tsv.gz"), sep="\t")
same_scores = bool(S_prim.shape == S_froz.shape and (S_prim.drop(columns=["s_raw"]).reset_index(drop=True).equals(S_froz.drop(columns=["s_raw"]).reset_index(drop=True))
                   or float(np.nanmax(np.abs(S_prim.s_scaled.values - S_froz.s_scaled.values))) == 0.0))
max_diff = float(np.nanmax(np.abs(S_prim.s_scaled.values - S_froz.s_scaled.values)))
P_all = B.prep(S_prim, "s_scaled")
E1sess = set(pd.read_csv(R("respecified/frozen_sessions.tsv"), sep="\t").session)
P_e1 = {k: v for k, v in P_all.items() if k in E1sess}
animal_label = json.load(open(R("animal_labels.json")))

def limits(P, seed, nboot=N_BOOT, block=BOOT_BLOCK):
    bs = B.block_bootstrap_animals(P, np.random.default_rng(seed), nboot=nboot, block=block)
    return {a: (float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))) for a, v in bs.items()}

def max_abs_diff(lim, ref):
    return max(max(abs(lim[a][0] - ref.loc[a, "boot_lo"]), abs(lim[a][1] - ref.loc[a, "boot_hi"])) for a in lim)

checks = {"n_sessions_all": len(P_all), "n_sessions_contrast": len(P_e1), "scores_files_identical": same_scores, "max_abs_score_difference": max_diff}
# 1. Table 1
ref1 = pd.read_csv(R("endpoint/primary_animal_bootstrap.tsv"), sep="\t").set_index("subject_id")
lim1 = limits(P_all, SEED)
checks["table1_regenerated_max_abs_diff"] = max_abs_diff(lim1, ref1)
# 2. Table S7, block 10 columns
BT = pd.read_csv(R("respecified/bootstrap_sensitivity.tsv"), sep="\t")
for label, P, seed in (("frozen_all38", P_all, SEED + 100 + 10), ("frozen_e1_sessions", P_e1, SEED + 100 + 10 + 50)):
    ref = BT[(BT.label == label) & (BT.block == 10)].set_index("subject_id")
    checks[f"s7_{label}_regenerated_max_abs_diff"] = max_abs_diff(limits(P, seed), ref)
print(json.dumps(checks, indent=1), flush=True)

# 4. Monte Carlo replicates (same population, block 10, 2,000 draws, independent streams)
rows = []
for pop, P, base in (("all38", P_all, SEED + 1000), ("sessions_of_contrast", P_e1, SEED + 2000)):
    for k in range(REPS):
        for a, (lo, hi) in limits(P, base + k).items():
            rows.append(dict(population=pop, replicate=k, seed=base + k, draws=N_BOOT, animal=animal_label[a], lo=lo, hi=hi))
    print(pop, "replicates done", round(time.time() - t0), "s", flush=True)
    for a, (lo, hi) in limits(P, base + 900, nboot=BIG).items():
        rows.append(dict(population=pop, replicate="large", seed=base + 900, draws=BIG, animal=animal_label[a], lo=lo, hi=hi))
mc = pd.DataFrame(rows); mc.to_csv(os.path.join(OUT, "mc_limits.tsv"), sep="\t", index=False)

summ = {}
for pop in ("all38", "sessions_of_contrast"):
    g = mc[(mc.population == pop) & (mc.replicate != "large")]
    big = mc[(mc.population == pop) & (mc.replicate == "large")].set_index("animal")
    summ[pop] = {}
    for an, h in g.groupby("animal"):
        summ[pop][an] = dict(lo_mean=float(h.lo.mean()), lo_sd=float(h.lo.std(ddof=1)), lo_min=float(h.lo.min()), lo_max=float(h.lo.max()),
                             hi_mean=float(h.hi.mean()), hi_sd=float(h.hi.std(ddof=1)), hi_min=float(h.hi.min()), hi_max=float(h.hi.max()),
                             hi_below_zero=int((h.hi < 0).sum()), lo_above_zero=int((h.lo > 0).sum()), n=int(len(h)),
                             lo_large=float(big.loc[an, "lo"]), hi_large=float(big.loc[an, "hi"]))
out = dict(checks=checks, replicates=REPS, draws_per_replicate=N_BOOT, draws_large=BIG, block=BOOT_BLOCK, seed_base=SEED, summary=summ)
json.dump(out, open(os.path.join(OUT, "mc_summary.json"), "w"), indent=1)
print(json.dumps({p: {a: {k: round(v, 4) if isinstance(v, float) else v for k, v in d.items()} for a, d in summ[p].items() if a in ("A2", "A4")} for p in summ}, indent=1))
print("done", round(time.time() - t0), "s")
