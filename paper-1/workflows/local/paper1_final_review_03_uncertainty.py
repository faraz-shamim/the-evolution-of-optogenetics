"""Step 3: uncertainty documentation and dependence-aware sensitivity for the pooled balanced error; unrounded values for the text.
Uses archived predictions only (no model is refitted). Run: python -X utf8 -I workflows/local/paper1_final_review_03_uncertainty.py"""
import sys, json
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from paper1_final_review_lib import *

PRIM = read_tsv(R / "kaggle_eval/predictions_primary.tsv")
P0 = label_set("P"); y, grp, studies = build(P0)
primary_study = {ids[i]: (sorted(set(ver[ids[i]]["verified_studies"].split(";")) - {""}) or sorted(studies[i]) or ["none"])[0] for i in y}
def stats(rs):
    ya = [r for r in rs if r["y"] == "1"]; yc = [r for r in rs if r["y"] == "0"]
    ea = np.mean([r["pred"] != "1" for r in ya]) if ya else np.nan; ec = np.mean([r["pred"] != "0" for r in yc]) if yc else np.nan
    return float(np.nanmean([ea, ec]))
def boot(rs, key, B=2000, seed=SEED):
    g = defaultdict(list)
    for r in rs: g[key(r)].append(r)
    keys = list(g); rng = np.random.default_rng(seed); out = []
    for _ in range(B):
        samp = [r for k in rng.choice(len(keys), len(keys)) for r in g[keys[k]]]
        out.append(stats(samp))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)), len(keys)
rows = []; info = {}
for sch in ("E1", "E2"):
    for m in ("B1", "B2", "B3_M2", "B3_M2b", "B4", "C1"):
        rs = [r for r in PRIM if r["scheme"] == sch and r["method"] == m]
        if m.startswith("B3"): rs = [r for r in rs if r["rule_dev"] != "1"]
        pt = stats(rs)
        lo1, hi1, k1 = boot(rs, lambda r: primary_study[r["id"]])
        lo2, hi2, k2 = boot(rs, lambda r: clus[r["id"]])
        lo3, hi3, k3 = boot(rs, lambda r: r["id"])
        row = dict(scheme=sch, method=m, n_events=len(rs), n_proteins=len({r["id"] for r in rs}), balanced_error=pt,
                   studycluster_lo=lo1, studycluster_hi=hi1, n_studycluster=k1, seqcluster40_lo=lo2, seqcluster40_hi=hi2, n_seqcluster40=k2,
                   protein_lo=lo3, protein_hi=hi3, n_protein_units=k3)
        if sch == "E1":
            lins = sorted({r["lineage"] for r in rs}); jk = []
            for L in lins:
                rr = [r for r in rs if r["lineage"] != L]; jk.append((L, stats(rr)))
            row["leave_one_lineage_range"] = f"{min(v for _, v in jk):.3f}-{max(v for _, v in jk):.3f}"; row["n_assigned_lineages"] = len(lins)
            row["leave_one_lineage_detail"] = ";".join(f"{L}:{v:.3f}" for L, v in jk)
        rows.append(row)
write_tsv("uncertainty_sensitivity.tsv", rows)
# study-cluster structure
sc = Counter(primary_study[r["id"]] for r in PRIM if r["scheme"] == "E1" and r["method"] == "B1")
sc2 = {s: [r["id"] for r in PRIM if r["scheme"] == "E2" and r["method"] == "B1" and primary_study[r["id"]] == s] for s in set(primary_study.values())}
info["E1_test_proteins_by_assigned_study_cluster"] = dict(sc)
info["n_distinct_assigned_studies_over_77"] = len(set(primary_study.values()))
info["E1_n_study_clusters_B1"] = len(sc)
info["E2_n_study_clusters_B1"] = len({primary_study[r["id"]] for r in PRIM if r["scheme"] == "E2" and r["method"] == "B1"})
info["E2_proteins_with_two_events"] = sorted(ids_ for ids_, c in Counter(r["id"] for r in PRIM if r["scheme"] == "E2" and r["method"] == "B1").items() if c > 1)
info["E1_n_seq_clusters_40"] = len({clus[r["id"]] for r in PRIM if r["scheme"] == "E1" and r["method"] == "B1"})
info["largest_cluster40_among_E1_test"] = Counter(clus[r["id"]] for r in PRIM if r["scheme"] == "E1" and r["method"] == "B1").most_common(3)
# undefined identities among primary proteins
und = [(ver[ids[i]]["symbol"], ver[ids[j]]["symbol"]) for i in y for j in y if i < j and np.isnan(IDM["linsi"][i, j])]
info["undefined_identity_pairs_within_primary_linsi"] = und
info["undefined_identity_pairs_all_linsi"] = int(np.isnan(IDM["linsi"][np.triu_indices(N, 1)]).sum())
# exact first-study rule
ex = [(ver[ids[i]]["symbol"], ver[ids[i]]["verified_studies"]) for i in y if len(set(ver[ids[i]]["verified_studies"].split(";")) - {""}) > 1]
info["primary_proteins_with_more_than_one_verifying_study"] = ex
# ---- unrounded comparisons for the text ----
ps = {(r["scheme"], r["method"]): r for r in read_tsv(R / "kaggle_eval/pooled_summary.tsv")}
mp = {(r["method"], r["population"]): r for r in read_tsv(R / "review_summaries/matched_populations_and_macro_E1.tsv")}
f = lambda x: float(x)
c1_67 = f(mp[("C1", "E1_all_67")]["balanced_error"]); c1_48 = f(mp[("C1", "E1_non_development_48")]["balanced_error"])
m2_67 = f(mp[("B3_M2", "E1_all_67")]["balanced_error"]); m2_48 = f(mp[("B3_M2", "E1_non_development_48")]["balanced_error"])
m2_67_ret = f(ps[("E1", "B3_M2_retro_all")]["balanced_error"]) if ("E1", "B3_M2_retro_all") in ps else None
info["unrounded"] = dict(C1_67=c1_67, C1_48=c1_48, M2_all67_matched=m2_67, M2_nondev48=m2_48, M2_retro_all_pooled=m2_67_ret,
                         diff_pooled_C1_67_minus_M2_48=m2_48 - c1_67, diff_matched48=m2_48 - c1_48, diff_matched67=m2_67 - c1_67,
                         NN_E1=f(ps[("E1", "B1")]["balanced_error"]), WH_E1=f(ps[("E1", "B2")]["balanced_error"]), Col_E1=f(ps[("E1", "B4")]["balanced_error"]), M2b_E1=f(ps[("E1", "B3_M2b")]["balanced_error"]),
                         M1_E1=f(ps[("E1", "B3_M1")]["balanced_error"]))
# best baseline is selected once from pooled E1 values
base = {m: f(ps[("E1", m)]["balanced_error"]) for m in ("B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4")}
info["best_baseline_pooled"] = min(base, key=base.get); info["baseline_pooled_values"] = base
json.dump(info, open(OUT / "uncertainty_info.json", "w"), indent=1, default=str)
for r in rows: print(r["scheme"], r["method"], r["n_events"], r["n_proteins"], f"{r['balanced_error']:.3f}", f"SC[{r['studycluster_lo']:.2f},{r['studycluster_hi']:.2f}] k={r['n_studycluster']}", f"C40[{r['seqcluster40_lo']:.2f},{r['seqcluster40_hi']:.2f}] k={r['n_seqcluster40']}", f"prot[{r['protein_lo']:.2f},{r['protein_hi']:.2f}]", r.get("leave_one_lineage_range", ""))
print(json.dumps(info, indent=1, default=str)[:3500])
