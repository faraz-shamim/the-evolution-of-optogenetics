"""Paper 1 (selectivity): re-aggregation of archived predictions and label decisions. No model is fitted and no split is changed.
Reads results/selectivity/{kaggle_eval,kaggle_align,dataset_verified,labels,kaggle_labels}; writes results/selectivity/review_summaries/*.tsv and review_numbers.json.
Run: python -X utf8 -I workflows/local/review_summaries.py"""
import csv, json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[2]; R = root / "results/selectivity"; OUT = R / "review_summaries"; OUT.mkdir(exist_ok=True)
rd = lambda p: list(csv.DictReader(open(R / p, encoding="utf-8"), delimiter="\t"))
def wr(name, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (OUT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
PRIM, SENS = rd("kaggle_eval/predictions_primary.tsv"), rd("kaggle_eval/predictions_sensitivity.tsv")
VER = {r["id"]: r for r in rd("dataset_verified/verified_labels.tsv")}; LIN = {r["id"]: r for r in rd("kaggle_align/lineage.tsv")}
N = {}

def stats(rs):
    a = [r for r in rs if r["y"] == "1"]; c = [r for r in rs if r["y"] == "0"]
    ea = float(np.mean([r["pred"] != "1" for r in a])) if a else None; ec = float(np.mean([r["pred"] != "0" for r in c])) if c else None
    be = float(np.mean([e for e in (ea, ec) if e is not None])) if (a or c) else None
    return dict(n=len(rs), n_anion=len(a), n_cation=len(c), err_anion=ea, err_cation=ec, balanced_error=be)
E1 = lambda m: [r for r in PRIM if r["scheme"] == "E1" and r["method"] == m]
nondev = lambda rs: [r for r in rs if r["rule_dev"] != "1"]
FOLDS = ["Cryptista", "Viridiplantae", "Stramenopiles", "Alveolata"]
METH = ["B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4", "C1"]

# 1. matched populations and lineage-macro means (E1)
rows = []
for m in METH:
    for pop, f in (("E1_all_67", lambda x: x), ("E1_non_development_48", nondev)):
        rs = f(E1(m)); rows.append(dict(method=m, population=pop, **stats(rs)))
        fv = [stats([r for r in rs if r["fold"] == L])["balanced_error"] for L in FOLDS]
        rows[-1]["macro_four_two_class_folds"] = float(np.mean(fv)); rows[-1]["fold_errors"] = ";".join(f"{L}:{v:.3f}" for L, v in zip(FOLDS, fv))
wr("matched_populations_and_macro_E1.tsv", rows)
get = lambda m, pop: next(r for r in rows if r["method"] == m and r["population"] == pop)
N["c1_67"], N["c1_48"] = get("C1", "E1_all_67")["balanced_error"], get("C1", "E1_non_development_48")["balanced_error"]
N["m2_67"], N["m2_48"] = get("B3_M2", "E1_all_67")["balanced_error"], get("B3_M2", "E1_non_development_48")["balanced_error"]
N["nn_macro"], N["c1_macro"], N["m2_macro"] = get("B1", "E1_all_67")["macro_four_two_class_folds"], get("C1", "E1_all_67")["macro_four_two_class_folds"], get("B3_M2", "E1_non_development_48")["macro_four_two_class_folds"]

# 2. events versus distinct proteins
ev = []
for sch in ("E1", "E2", "E5"):
    rs = [r for r in PRIM if r["scheme"] == sch and r["method"] == "B1"]; ev.append(dict(scheme=sch, events=len(rs), distinct_proteins=len({r["id"] for r in rs})))
pool = [r for r in PRIM if r["scheme"] in ("E1", "E2") and r["method"] == "B1"]
ev.append(dict(scheme="E1+E2", events=len(pool), distinct_proteins=len({r["id"] for r in pool})))
hi = [r for r in pool if float(r["nearest_identity"]) >= 0.40]
ev.append(dict(scheme="E1+E2, nearest identity >= 0.40", events=len(hi), distinct_proteins=len({r["id"] for r in hi}), by_scheme=";".join(f"{k}:{v}" for k, v in Counter(r["scheme"] for r in hi).items())))
wr("events_vs_proteins.tsv", ev)
N["e2_events"], N["e2_distinct"] = ev[1]["events"], ev[1]["distinct_proteins"]; N["pool_events"], N["pool_distinct"] = ev[3]["events"], ev[3]["distinct_proteins"]
N["hi_events"], N["hi_distinct"], N["hi_all_E2"] = ev[4]["events"], ev[4]["distinct_proteins"], all(r["scheme"] == "E2" for r in hi)

# 3. E1 nearest-neighbour error by observed nearest identity
bins = [("<25%", -1, .25), ("25-30%", .25, .30), ("30-40%", .30, .40)]
wr("e1_nn_error_by_identity_bin.tsv", [dict(bin=b, n=len(rs), errors=sum(r["pred"] != r["y"] for r in rs), anion_n=sum(r["y"] == "1" for r in rs), cation_n=sum(r["y"] == "0" for r in rs),
   cation_errors=sum(r["y"] == "0" and r["pred"] != "0" for r in rs), anion_errors=sum(r["y"] == "1" and r["pred"] != "1" for r in rs))
   for b, lo, hi_ in bins for rs in [[r for r in E1("B1") if lo <= float(r["nearest_identity"]) < hi_]]])
N["e1_below30"] = sum(1 for r in E1("B1") if float(r["nearest_identity"]) < .30); N["e1_n"] = len(E1("B1"))

# 4. G5 variants (E1 held-out proteins)
def grp(r): return LIN[r["id"]]["catalogue_taxonomic_group"]
isCP = lambda r: grp(r).startswith("Cryptista: Cryptophyceae") or grp(r).startswith("Viridiplantae: Chlorophyta")
g5 = []
for name, f in (("outside Cryptophyceae and Chlorophyta (plan definition)", lambda r: not isCP(r)), ("outside all Cryptista and Viridiplantae", lambda r: r["lineage"] not in ("Cryptista", "Viridiplantae"))):
    rs = [r for r in E1("B1") if f(r)]; s = stats(rs)
    g5.append(dict(definition=name, n=s["n"], n_anion=s["n_anion"], n_cation=s["n_cation"], nn_anion_errors=sum(r["y"] == "1" and r["pred"] != "1" for r in rs), nn_cation_errors=sum(r["y"] == "0" and r["pred"] != "0" for r in rs)))
wr("g5_variants.tsv", g5); N["g5_plan"], N["g5_broad"] = g5[0], g5[1]

# 5. anchors from the unassigned lineage in E1 nearest-neighbour predictions
un = {i for i, r in LIN.items() if r["lineage"] == "unassigned" or "contamination" in r["species"].lower()}
anc = [r for r in E1("B1") if r["extra"] in un]; N["unassigned_anchor_n"] = len(anc); N["unassigned_anchor_errors"] = sum(r["pred"] != r["y"] for r in anc)
N["unassigned_anchor_by_fold"] = dict(Counter(r["fold"] for r in anc))

# 6. confounding counts
P = [v for v in VER.values() if v["status"] in ("verified_E", "verified_S")]
cry = [v for v in P if LIN[v["id"]]["lineage"] == "Cryptista" and v["label"] == "anion"]
N["cry_anion"], N["cry_anion_one_study"] = len(cry), sum("10.1038/srep43358" in v["verified_studies"].split(";") for v in cry)
unv = [v for v in VER.values() if v["status"] == "unverified"]
N["unverified_vir_cation"], N["unverified_n"] = sum(LIN[v["id"]]["lineage"] == "Viridiplantae" and v["label"] == "cation" for v in unv), len(unv)

# 7. unverified labels by retrieval status of their cited sources
dec = rd("labels/decisions_pairs.tsv"); SR = {r["doi"].lower(): r["status"] for r in rd("kaggle_labels/source_retrieval.tsv")}
by = defaultdict(list)
for d in dec: by[d["id"]].append(d)
cnt = Counter()
for v in unv: cnt["|".join(sorted({SR.get(d["doi"].lower(), "none") for d in by[v["id"]]}))] += 1
N["unverified_retrieval"] = dict(cnt)
cls = Counter((v["status"], v["label"]) for v in VER.values() if v["status"] not in ("verified_E", "verified_S")); N["excluded_by_status_class"] = {f"{a}:{b}": c for (a, b), c in cls.items()}

# 8. E2 study folds
cit = rd("kaggle_eval/predictions_primary.tsv"); vs = Counter(s for v in P for s in v["verified_studies"].split(";") if s)
e2 = [r for r in PRIM if r["scheme"] == "E2" and r["method"] == "B1"]
wr("e2_folds.tsv", [dict(study=f, events=n, primary_proteins_verified_by_study=vs.get(f, 0)) for f, n in sorted(Counter(r["fold"] for r in e2).items())])
N["e2_folds"] = len({r["fold"] for r in e2}); N["e2_folds_without_verified"] = sum(1 for f in {r["fold"] for r in e2} if vs.get(f, 0) == 0)

# 9. B2 floor 0.25 abstentions
f = [r for r in SENS if r["config"] == "b2_floor025" and r["scheme"] == "E1" and r["method"] == "B2"]; ab = [r for r in f if r["pred"] == "-1"]; iss = [r for r in f if r["pred"] != "-1"]
wr("b2_floor025_abstentions.tsv", [dict(group=k, abstentions=v) for k, v in Counter(r["fold"] for r in ab).items()] + [dict(group="anion", abstentions=sum(r["y"] == "1" for r in ab)), dict(group="cation", abstentions=sum(r["y"] == "0" for r in ab))])
N["b2_ab_n"], N["b2_ab_crypt"], N["b2_issued"], N["b2_issued_errors"] = len(ab), sum(r["fold"] == "Cryptista" for r in ab), len(iss), sum(r["pred"] != r["y"] for r in iss)
N["b2_primary_abstentions"] = sum(r["pred"] == "-1" for r in PRIM if r["method"] == "B2")

# 10. configuration denominators for the green-algal cation channels
den = []
for cfg in ["primary"] + sorted({r["config"] for r in SENS}):
    src = PRIM if cfg == "primary" else [r for r in SENS if r["config"] == cfg]
    v = [r for r in src if r["scheme"] == "E1" and r["fold"] == "Viridiplantae" and r["y"] == "0"]
    den.append(dict(config=cfg, nn_cation_n=len({r["id"] for r in v if r["method"] == "B1"}), m2_non_dev_cation_n=len({r["id"] for r in v if r["method"] == "B3_M2" and r["rule_dev"] != "1"})))
wr("viridiplantae_cation_denominators.tsv", den); N["den"] = {d["config"]: (d["nn_cation_n"], d["m2_non_dev_cation_n"]) for d in den}

# 11. M2 misses by lineage (confirmatory cation channels)
m2 = {L: (sum(r["pred"] != "0" for r in nondev(E1("B3_M2")) if r["fold"] == L and r["y"] == "0"), sum(r["fold"] == L and r["y"] == "0" for r in nondev(E1("B3_M2")))) for L in FOLDS}
N["m2_miss_by_lineage"] = m2
json.dump(N, open(OUT / "review_numbers.json", "w"), indent=1, default=float); print(json.dumps(N, indent=1, default=float)[:2500])
