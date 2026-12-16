"""Step 2: post hoc sensitivity analyses requested in the final review. Archived primary outputs are not modified.
Run: python -X utf8 -I workflows/local/paper1_final_review_02_sensitivities.py"""
import sys, json
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from paper1_final_review_lib import *

P0 = label_set("P"); y, grp, studies = build(P0)
LIN_ORDER = ["Cryptista", "Viridiplantae", "Stramenopiles", "Alveolata", "Ancyromonadida", "Giant viruses", "Provora"]
def e2_folds(y, grp, studies, tr_filter=None):
    P = sorted(y); cnt = Counter(s for i in P for s in studies[i]); out = []
    for s in sorted(cnt):
        if cnt[s] < 2: continue
        te = [i for i in P if s in studies[i]]; gt = {grp[i] for i in te}
        tr = [i for i in P if not (studies[i] & {s}) and grp[i] not in gt and (tr_filter is None or tr_filter(i, s))]
        out.append((s, te, tr))
    return out
def summarize(rows, folds_key="fold"):
    """per-method pooled stats (rules: non-development proteins only) and per-fold two-class balanced errors"""
    out = {}
    for m in METHODS:
        rs = [r for r in rows if r["method"] == m]
        if m in RULES: rs = [r for r in rs if not r["rule_dev"]]
        out[m] = class_errors(rs)
        out[m]["per_fold"] = {f: class_errors([r for r in rs if r["fold"] == f]) for f in sorted({r["fold"] for r in rs})}
    return out
def flat(tag, summ, rows_out):
    for m, s in summ.items():
        rows_out.append(dict(analysis=tag, method=m, n=s["n"], n_anion=s["n_anion"], n_cation=s["n_cation"], err_anion=s["err_anion"], err_cation=s["err_cation"], balanced_error=s["balanced_error"]))
res_rows = []; fold_rows = []
def fold_flat(tag, summ):
    for m, s in summ.items():
        for f, v in s["per_fold"].items():
            fold_rows.append(dict(analysis=tag, method=m, fold=f, **v))

# ---------- reference runs (primary E1, E2) ----------
f1 = e1_folds(y, grp); r1, ex1 = run_folds(f1, y); s1 = summarize(r1); flat("E1_primary_recomputed", s1, res_rows); fold_flat("E1_primary_recomputed", s1)
f2 = e2_folds(y, grp, studies); r2, _ = run_folds(f2, y); s2 = summarize(r2); flat("E2_primary_recomputed", s2, res_rows)
meta = dict(n_primary=len(y), E1_train_sizes={n: len(tr) for n, te, tr in f1}, E1_test_sizes={n: len(te) for n, te, tr in f1})

# ---------- S1: no unassigned proteins in training ----------
un = lambda i: lineage[ids[i]] == "unassigned"
f1u = e1_folds(y, grp, tr_filter=lambda i, L: not un(i)); r1u, _ = run_folds(f1u, y); s1u = summarize(r1u); flat("S1_E1_no_unassigned_training", s1u, res_rows); fold_flat("S1_E1_no_unassigned_training", s1u)
f2u = e2_folds(y, grp, studies, tr_filter=lambda i, s: not un(i)); r2u, _ = run_folds(f2u, y); s2u = summarize(r2u); flat("S1_E2_no_unassigned_training", s2u, res_rows)
meta["S1_E1_train_sizes"] = {n: len(tr) for n, te, tr in f1u}
meta["n_unassigned_primary"] = sum(un(i) for i in y)
# which NN predictions changed
chg = []
A = {(r["method"], r["id"]): r for r in r1}
for r in r1u:
    a = A[(r["method"], r["id"])]
    if a["pred"] != r["pred"]: chg.append(dict(method=r["method"], id=r["id"], symbol=ver[r["id"]]["symbol"], fold=r["fold"], y=r["y"], pred_primary=a["pred"], pred_no_unassigned=r["pred"]))
write_tsv("s1_changed_predictions_E1.tsv", chg)
# anchors that were unassigned
anc = [dict(id=r["id"], symbol=ver[r["id"]]["symbol"], fold=r["fold"], y=r["y"], pred_primary=r["pred"], anchor=r["extra"], anchor_symbol=ver[r["extra"]]["symbol"],
            new_anchor=next(x["extra"] for x in r1u if x["method"] == "B1" and x["id"] == r["id"]), pred_new=next(x["pred"] for x in r1u if x["method"] == "B1" and x["id"] == r["id"]))
       for r in r1 if r["method"] == "B1" and un(pos[r["extra"]])]
write_tsv("s1_unassigned_anchor_predictions.tsv", anc)

# ---------- duplicate-group exclusion across lineage boundaries (E1) ----------
dd = []
for name, te, tr in f1:
    gt = {grp[i] for i in te}
    removed = [i for i in y if i not in te and grp[i] in gt]
    dd.append(dict(fold=name, n_test=len(te), n_removed_from_training_by_duplicate_group=len(removed), removed=";".join(ver[ids[i]]["symbol"] for i in removed)))
write_tsv("e1_duplicate_group_exclusions.tsv", dd)

# ---------- S3: tied single columns in the Viridiplantae fold ----------
b4 = ex1["Viridiplantae"]["_b4_scores"]; best = ex1["Viridiplantae"]["_b4_best"]; maj = ex1["Viridiplantae"]["_b4_maj"]
tied = sorted(c for c, (ba, lk) in b4.items() if abs(ba - best[0]) <= 1e-12)
inv = {c: p for p, c in NUMB["linsi"].items()}   # alignment column -> CrChR2 position (only for columns with a CrChR2 residue)
vte = next(te for n, te, tr in f1 if n == "Viridiplantae")
tie_rows = []
for c in tied:
    ba, lk = b4[c]
    preds = [lk.get(ALN["linsi"][t, c], maj) for t in vte]
    rs = [dict(y=y[t], pred=p) for t, p in zip(vte, preds)]
    ce = class_errors(rs)
    tie_rows.append(dict(alignment_column_0based=c, crchr2_position=inv.get(c, ""), training_balanced_accuracy=round(ba, 4), is_chosen_column=int(c == best[1]),
                         err_anion=ce["err_anion"], err_cation=ce["err_cation"], balanced_error=ce["balanced_error"], n_cation=ce["n_cation"], n_anion=ce["n_anion"],
                         cation_residues=";".join(f"{k}:{v}" for k, v in sorted(Counter(ALN['linsi'][t, c] for t in vte if y[t] == 0).items())),
                         training_lookup=";".join(f"{k}->{'anion' if v==1 else 'cation'}" for k, v in sorted(lk.items()))))
write_tsv("s3_tied_columns_viridiplantae.tsv", tie_rows)
meta["tied_columns"] = tied; meta["chosen_column"] = best[1]; meta["best_training_ba"] = best[0]
# anything that changes if the chosen column differs: E1 pooled balanced error for B4 if the Viridiplantae fold used each tied column
base_other = [r for r in r1 if r["method"] == "B4" and r["fold"] != "Viridiplantae"]
for row in tie_rows:
    c = row["alignment_column_0based"]; lk = b4[c][1]
    vr = [dict(y=y[t], pred=lk.get(ALN["linsi"][t, c], maj)) for t in vte]
    ce = class_errors(base_other + vr); row["E1_pooled_balanced_error_if_used"] = ce["balanced_error"]
write_tsv("s3_tied_columns_viridiplantae.tsv", tie_rows)

# ---------- S4: AtACR anchor dependence (Viridiplantae fold) ----------
at = pos[next(k for k, v in ver.items() if v["symbol"] == "AtACR")]
ia = at
close30 = [j for j in y if j != ia and ident("linsi", ia, j) >= 0.30 and lineage[ids[j]] != "Viridiplantae"]
anch = []
def variant(tag, remove):
    folds = [(n, te, [i for i in tr if i not in remove]) for n, te, tr in f1 if n == "Viridiplantae"]
    rr, _ = run_folds(folds, y); ss = summarize(rr)
    for m in ("B1", "B2", "B4", "C1", "B3_M2"):
        s = ss[m]; res_rows.append(dict(analysis=tag, method=m, n=s["n"], n_anion=s["n_anion"], n_cation=s["n_cation"], err_anion=s["err_anion"], err_cation=s["err_cation"], balanced_error=s["balanced_error"]))
    for r in rr:
        if r["method"] == "B1": anch.append(dict(analysis=tag, id=r["id"], symbol=ver[r["id"]]["symbol"], y=r["y"], pred=r["pred"], anchor=ver[r["extra"]]["symbol"], anchor_lineage=lineage[r["extra"]], identity=r["nearest_identity"]))
    return rr
variant("S4_Viridiplantae_baseline", set())
variant("S4_Viridiplantae_AtACR_removed", {at})
variant("S4_Viridiplantae_AtACR_and_training_proteins_ge30pct_to_AtACR_removed", {at, *close30})
write_tsv("s4_anchor_predictions.tsv", anch)
meta["AtACR_close30_removed_symbols"] = [ver[ids[j]]["symbol"] for j in close30]

# ---------- S5: proton-flag adjudication ----------
orig_proton = {k for k, v in ver.items() if v["is_proton"] == "1"}
src_proton = {k for k, v in ver.items() if v["symbol"] in ("CrChR1", "CaChR1", "CyChR1", "CtCCR", "MsCCR", "CsCCR")}
union = orig_proton | src_proton
def label_set_proton(flagged):
    return {k: v for k, v in label_set("noK").items() if k not in flagged}
variants = {"noKH_original_flag": {k: v for k, v in label_set("noKH").items()},
            "noKH_corrected_flag_union": label_set_proton(union),
            "noKH_source_adjudicated_only": label_set_proton(src_proton)}
prot_rows = []
for tag, ys in variants.items():
    yy, gg, ss_ = build(ys)
    ra, _ = run_folds(e1_folds(yy, gg), yy); sa = summarize(ra); flat(f"S5_E1_{tag}", sa, res_rows); fold_flat(f"S5_E1_{tag}", sa)
    rb, _ = run_folds(e2_folds(yy, gg, ss_), yy); sb = summarize(rb); flat(f"S5_E2_{tag}", sb, res_rows)
    vf = [r for r in ra if r["method"] == "B1" and r["fold"] == "Viridiplantae" and r["y"] == 0]
    prot_rows.append(dict(config=tag, n_E1=len({r["id"] for r in ra if r["method"] == "B1"}), n_viridiplantae_cation=len(vf)))
meta["proton_flag_original"] = sorted(ver[k]["symbol"] for k in orig_proton)
meta["proton_flag_source_adjudicated"] = sorted(ver[k]["symbol"] for k in src_proton)
meta["proton_flag_corrected_union"] = sorted(ver[k]["symbol"] for k in union)
meta["proton_configs"] = prot_rows

write_tsv("final_review_pooled_results.tsv", res_rows)
write_tsv("final_review_per_fold_results.tsv", fold_rows)
json.dump(meta, open(OUT / "final_review_meta.json", "w"), indent=1, default=str)
print("done", len(res_rows), len(fold_rows))
