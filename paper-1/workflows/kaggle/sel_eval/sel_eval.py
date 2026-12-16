"""Selectivity paper, step 3: held-out evaluation exactly as frozen in protocol/selectivity_transfer.md. Kaggle only."""
import csv, hashlib, json, sys, warnings
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
warnings.filterwarnings("ignore")

ROOT, INP = Path("/kaggle/working"), Path("/kaggle/input")
if not ROOT.is_dir() or not INP.is_dir():
    raise SystemExit("Run this experiment on Kaggle.")
def find(name):
    hits = [p for p in INP.rglob(name)]
    assert len(hits) == 1, (name, hits)
    return hits[0]
def read_tsv(p):
    with open(p, encoding="utf-8") as f: return list(csv.DictReader(f, delimiter="\t"))
def write_tsv(name, rows):
    if not rows: rows = [dict(empty="")]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (ROOT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows)

# ---------------- inputs ----------------
ids = [r["id"] for r in read_tsv(find("lineage.tsv"))]
N = len(ids); pos = {k: i for i, k in enumerate(ids)}
lineage = {}
for r in read_tsv(find("lineage.tsv")):   # Amendment 1 A5: contaminant species strings -> unassigned
    lineage[r["id"]] = "unassigned" if "contamination" in r["species"].lower() else r["lineage"]
dups = {r["id"]: r for r in read_tsv(find("duplicate_groups.tsv"))}
clus = {r["id"]: r["cluster40"] for r in read_tsv(find("clusters_40.tsv"))}
IDM = {a: np.load(find(f"identity_{a}.npz"))["identity"] for a in ("linsi", "auto")}
def fasta(p):
    d = {}
    for part in Path(p).read_text().split(">")[1:]:
        t, *s = part.splitlines(); d[t.strip()] = "".join(s).upper()
    return d
ALN = {a: np.array([list(fasta(find(f"{a}.faa"))[k]) for k in ids]) for a in ("linsi", "auto")}
NUMB = {a: {int(r["crchr2_position"]): int(r["alignment_column_0based"]) for r in read_tsv(find(f"crchr2_numbering_{a}.tsv"))} for a in ("linsi", "auto")}
qc = json.loads(find("alignment_qc.json").read_text())
VER = read_tsv(find("verified_labels.tsv"))
catalogue_group = {}
try:
    catalogue_group = {r["id"]: r["chr_group"] for r in read_tsv(find("catalogue_groups.tsv"))}
except AssertionError:
    pass

ver = {r["id"]: r for r in VER}
def label_set(kind):
    out = {}
    for r in VER:
        if r["engineered"] == "1": continue
        st = r["status"]
        ok = {"P": st in ("verified_E", "verified_S"), "E": st == "verified_E", "withG": st in ("verified_E", "verified_S", "group_level"),
              "noKH": st in ("verified_E", "verified_S") and r["is_potassium"] != "1" and r["is_proton"] != "1",
              "trust": st in ("verified_E", "verified_S", "unverified"),
              "noK": st in ("verified_E", "verified_S") and r["is_potassium"] != "1"}[kind]
        if ok and r["label"] in ("anion", "cation"): out[r["id"]] = 1 if r["label"] == "anion" else 0
    return out

ACID = set("DE")
METHODS = ["B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4", "C1"]
RULES = ("B3_M1", "B3_M2", "B3_M2b")
SEED = 20261215

# ---------------- helpers ----------------
def ident(a, i, j):
    v = IDM[a][i, j]; return -1.0 if np.isnan(v) else float(v)

def predict_all(a, tr, te, y, params):
    """tr, te: lists of indices into ids; y: dict index->label. Returns {method: [(pred, nearest_identity, extra)]}"""
    ytr = np.array([y[i] for i in tr]); out = {m: [] for m in METHODS}
    idm = IDM[a]; floor = params.get("b2_floor", 0.20)
    near = {}
    for t in te:
        sims = np.array([ident(a, t, j) for j in tr]); near[t] = (sims.max() if len(sims) else -1.0, sims)
    # B1, B2
    for t in te:
        nmax, sims = near[t]
        top = np.where(np.abs(sims - nmax) < 1e-9)[0]
        cls = ytr[top]
        if len(set(cls)) == 1: p = int(cls[0])
        else:
            s1 = sims[top][cls == 1].sum(); s0 = sims[top][cls == 0].sum()
            p = 1 if s1 > s0 else (0 if s0 > s1 else -1)
        out["B1"].append((p, nmax, ids[tr[int(np.argmax(sims))]] if len(tr) else ""))
        w = np.maximum(sims - floor, 0) ** 2
        if w.sum() == 0: p2 = -1
        else:
            sc = (w * np.where(ytr == 1, 1, -1)).sum(); p2 = 1 if sc > 0 else (0 if sc < 0 else -1)
        out["B2"].append((p2, nmax, ""))
    # B3 motifs (training-free)
    nm = NUMB[a]; A = ALN[a]
    def acidic(t, p): return A[t, nm[p]] in ACID if p in nm else False
    for t in te:
        m1 = 0 if acidic(t, 90) else 1
        cnt = sum(acidic(t, p) for p in (83, 90, 97, 101, 123, 253))
        out["B3_M1"].append((m1, near[t][0], ""))
        out["B3_M2"].append((0 if cnt >= 3 else 1, near[t][0], str(cnt)))
        c2 = sum(acidic(t, p) for p in (83, 97, 101))
        out["B3_M2b"].append((0 if c2 >= 2 else 1, near[t][0], str(c2)))
    # B4 and C1 use training columns
    Atr = A[tr]; gapfrac = (Atr == "-").mean(0); cols = np.where(gapfrac <= 0.20)[0]
    maj = 1 if ytr.sum() * 2 > len(ytr) else (0 if ytr.sum() * 2 < len(ytr) else 1)
    best = (-1, None, None)
    for c in cols:
        lookup = {}
        for r in set(Atr[:, c]):
            m = ytr[Atr[:, c] == r]; lookup[r] = 1 if m.sum() * 2 > len(m) else (0 if m.sum() * 2 < len(m) else maj)
        pr = np.array([lookup[r] for r in Atr[:, c]])
        ba = np.mean([(pr[ytr == k] == k).mean() for k in (0, 1)])
        if ba > best[0] + 1e-12: best = (ba, int(c), lookup)
    _, bc, lk = best
    for t in te: out["B4"].append((lk.get(A[t, bc], maj), near[t][0], f"col{bc}"))
    # C1
    letters = sorted(set(Atr[:, cols].ravel()) | set(A[te][:, cols].ravel()))
    def enc(rows):
        X = np.zeros((len(rows), len(cols) * len(letters)), dtype=np.float32)
        for k, c in enumerate(cols):
            for li, L in enumerate(letters): X[:, k * len(letters) + li] = (A[rows, c] == L)
        return X
    Xtr = enc(tr); Xte = enc(te)
    lins = np.array([lineage[ids[i]] for i in tr]); bestC, bestE = 1.0, 9
    ulin = sorted(set(lins))
    if len(ulin) >= 3:
        for C in (0.01, 0.1, 1, 10):
            errs = []
            for g in ulin:
                te_m = lins == g; tr_m = ~te_m
                if len(set(ytr[tr_m])) < 2: continue
                clf = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(Xtr[tr_m], ytr[tr_m])
                pr = clf.predict(Xtr[te_m]); errs += list(pr != ytr[te_m])
            if errs and np.mean(errs) < bestE - 1e-12: bestE, bestC = np.mean(errs), C
    clf = LogisticRegression(C=bestC, class_weight="balanced", max_iter=2000).fit(Xtr, ytr)
    for t, p in zip(te, clf.predict(Xte)): out["C1"].append((int(p), near[t][0], f"C={bestC}"))
    return out

def supported(tr, y): 
    c = Counter(y[i] for i in tr); return c[0] >= 5 and c[1] >= 5, c

def check_split(tr, te, grp, studies=None, sset=None):
    gtest = {grp[i] for i in te}
    assert not any(grp[i] in gtest for i in tr), "duplicate group crosses split"
    assert not (set(tr) & set(te))
    if studies is not None:
        assert all(studies[i] & sset for i in te), "test protein does not cite the held-out study"
        assert not any(studies[i] & sset for i in tr), "held-out study crosses split"

def run_scheme(scheme, a, y, grp, studies, params, rows_pred, rows_fold, tag=""):
    P = sorted(y)
    folds = []
    if scheme == "E1":
        for L in sorted({lineage[ids[i]] for i in P} - {"unassigned"}):
            te = [i for i in P if lineage[ids[i]] == L]; folds.append((L, te, None))
    elif scheme == "E2":
        cnt = Counter(s for i in P for s in studies[i])
        for s in sorted(cnt):
            if cnt[s] >= 2: folds.append((s, [i for i in P if s in studies[i]], {s}))
    elif scheme == "E5":
        cl = defaultdict(list)
        for i in P: cl[clus[ids[i]]].append(i)
        for c, te in sorted(cl.items()): folds.append((f"cluster{c}", te, None))
    for name, te, sset in folds:
        gt = {grp[i] for i in te}
        if scheme == "E2":
            tr = [i for i in P if not (studies[i] & sset) and grp[i] not in gt]
        else:
            tr = [i for i in P if i not in te and grp[i] not in gt]
        check_split(tr, te, grp, studies if scheme == "E2" else None, sset)
        ok, c = supported(tr, y)
        base = dict(config=tag, scheme=scheme, fold=name, n_train=len(tr), n_train_anion=c[1], n_train_cation=c[0], supported=int(ok), n_test=len(te),
                    n_test_anion=sum(y[i] == 1 for i in te), n_test_cation=sum(y[i] == 0 for i in te))
        if not ok:
            rows_fold.append(dict(base, method="all", note="unsupported task: training lacks 5 proteins of one class")); continue
        res = predict_all(a, tr, te, y, params)
        for m in METHODS:
            for t, (p, nid, ex) in zip(te, res[m]):
                rows_pred.append(dict(config=tag, scheme=scheme, fold=name, method=m, id=ids[t], y=y[t], pred=p, nearest_identity=round(nid, 4), extra=ex,
                                      lineage=lineage[ids[t]], rule_dev=int(ver[ids[t]]["rule_development"] == "1")))

def summarize(preds, extra_filter=None):
    """fold-level summary from the prediction rows"""
    rows = []
    by = defaultdict(list)
    for r in preds: by[(r["config"], r["scheme"], r["fold"], r["method"])].append(r)
    for (cfg, sch, fold, m), rs in sorted(by.items()):
        if m in RULES: rs_c = [r for r in rs if not r["rule_dev"]]
        else: rs_c = rs
        for variant, R in (("confirmatory", rs_c), ("all", rs)):
            if variant == "all" and m not in RULES: continue
            if not R: continue
            ya = [r for r in R if r["y"] == 1]; yc = [r for r in R if r["y"] == 0]
            ea = float(np.mean([r["pred"] != 1 for r in ya])) if ya else None
            ec = float(np.mean([r["pred"] != 0 for r in yc])) if yc else None
            rows.append(dict(config=cfg, scheme=sch, fold=fold, method=m + ("_retro_all" if variant == "all" else ""), n_test=len(R), n_anion=len(ya), n_cation=len(yc),
                             err_anion=ea, err_cation=ec, balanced_error=(0.5 * (ea + ec) if ea is not None and ec is not None else None),
                             error_all=float(np.mean([r["pred"] != r["y"] for r in R])), n_abstain=sum(r["pred"] == -1 for r in R),
                             mean_nearest_identity=float(np.mean([r["nearest_identity"] for r in R])), min_nearest_identity=float(np.min([r["nearest_identity"] for r in R]))))
    return rows

# ---------------- main runs ----------------
P0 = label_set("P")
def build(yset, dupkey="group95"):
    y = {pos[k]: v for k, v in yset.items()}
    grp = {i: dups[ids[i]][dupkey] for i in y}
    studies = {i: set(ver[ids[i]]["all_sources"].split(";")) - {"", "NO_DOI_PARSED"} for i in y}
    return y, grp, studies

gates = dict(G1_catalogue=True, n_P=len(P0), P_anion=sum(v == 1 for v in P0.values()), P_cation=sum(v == 0 for v in P0.values()))
y, grp, studies = build(P0)
gates["P_studies"] = len(set().union(*[set(ver[ids[i]]["verified_studies"].split(";")) - {""} for i in y]))
lin_counts = Counter(lineage[ids[i]] for i in y)
gates["lineages_with_ge3"] = sorted(k for k, v in lin_counts.items() if v >= 3 and k != "unassigned")
gates["G2_frozen_lineage_criterion_met"] = bool(len(gates["lineages_with_ge3"]) >= 5)
gates["G2"] = bool(len(P0) >= 60 and gates["P_anion"] >= 20 and gates["P_cation"] >= 20 and gates["P_studies"] >= 8)  # lineage component handled by Amendment 1 A7
gates["G3"] = bool(qc["gate_G3"].get("G3_residues_ok"))
gates["lineage_counts_P"] = dict(lin_counts)
(ROOT / "gates.json").write_text(json.dumps(gates, indent=1))
print(json.dumps(gates, indent=1), flush=True)
if not gates["G2"] or not gates["G3"]:
    print("EXECUTION GATE FAILED - stopping before evaluation per protocol"); sys.exit(0)

preds, folds_unsupported = [], []
for sch in ("E1", "E2", "E5"):
    run_scheme(sch, "linsi", y, grp, studies, {}, preds, folds_unsupported, tag="primary")

# E3 identity-pruned leave-one-out
e3 = []
P = sorted(y)
for t in (0.90, 0.70, 0.50, 0.40, 0.30):
    for q in P:
        tr = [i for i in P if i != q and grp[i] != grp[q] and ident("linsi", q, i) < t]
        ok, c = supported(tr, y)
        if not ok:
            folds_unsupported.append(dict(config="primary", scheme="E3", fold=f"{ids[q]}@{t}", method="all", supported=0, n_train=len(tr), note="unsupported")); continue
        res = predict_all("linsi", tr, [q], y, {})
        for m in METHODS:
            p, nid, ex = res[m][0]
            e3.append(dict(threshold=t, id=ids[q], method=m, y=y[q], pred=p, nearest_identity=round(nid, 4), lineage=lineage[ids[q]], rule_dev=int(ver[ids[q]]["rule_development"] == "1"), n_train=len(tr)))
write_tsv("e3_identity_pruned.tsv", e3)

# E4 random optimism diagnostic
e4 = []
Pl = np.array(P); yl = np.array([y[i] for i in P]); gl = np.array([grp[i] for i in P])
for rep in range(20):
    sk = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep)
    for f, (tri, tei) in enumerate(sk.split(Pl, yl, gl)):
        tr, te = list(Pl[tri]), list(Pl[tei]); check_split(tr, te, grp)
        if not supported(tr, y)[0]: continue
        res = predict_all("linsi", tr, te, y, {})
        for m in METHODS:
            for t, (p, nid, ex) in zip(te, res[m]):
                e4.append(dict(rep=rep, fold=f, method=m, id=ids[t], y=y[t], pred=p, nearest_identity=round(nid, 4), rule_dev=int(ver[ids[t]]["rule_development"] == "1")))
write_tsv("e4_random_predictions.tsv", e4)

# sensitivity runs (E1 and E2 only; E3 curve for the alignment sensitivity)
sens_preds = []
def sens(tag, a="linsi", yset=None, dupkey="group95", params=None, drop_study=None):
    yy = dict(yset if yset is not None else P0)
    if drop_study:
        yy = {k: v for k, v in yy.items() if drop_study not in ver[k]["all_sources"].split(";")}
    y2, g2, s2 = build(yy, dupkey)
    if len(y2) < 20: return
    for sch in ("E1", "E2"): run_scheme(sch, a, y2, g2, s2, params or {}, sens_preds, folds_unsupported, tag=tag)
sens("dup90", dupkey="group90"); sens("dup99", dupkey="group99")
sens("labels_E_only", yset=label_set("E")); sens("labels_catalogue_trust", yset=label_set("trust")); sens("no_potassium", yset=label_set("noK"))
sens("labels_noKH", yset=label_set("noKH")); sens("labels_with_group_level", yset=label_set("withG"))
sens("align_auto", a="auto"); sens("b2_floor015", params=dict(b2_floor=0.15)); sens("b2_floor025", params=dict(b2_floor=0.25))
bigs = Counter(s for i in y for s in studies[i])
for s, c in sorted(bigs.items()):
    if c > 10: sens(f"drop_study_{s}", drop_study=s)

# ---------------- outputs ----------------
write_tsv("predictions_primary.tsv", preds)
write_tsv("predictions_sensitivity.tsv", sens_preds)
fold_rows = summarize(preds) + summarize(sens_preds)
write_tsv("fold_summary.tsv", fold_rows)
write_tsv("unsupported_folds.tsv", folds_unsupported)

# fold-level supported-task table (n test etc.) for primary
tasks = []
for sch in ("E1", "E2", "E5"):
    seen = {}
    for r in preds:
        if r["scheme"] == sch and r["method"] == "B1": seen.setdefault(r["fold"], []).append(r)
    for f, rs in seen.items(): tasks.append(dict(scheme=sch, fold=f, n_test=len(rs)))
write_tsv("supported_tasks.tsv", tasks)

# pooled + bootstrap
rng = np.random.default_rng(SEED)
prim = {p: [r for r in preds if r["scheme"] == p[0] and r["method"] == p[1]] for p in {(r["scheme"], r["method"]) for r in preds}}
def pooled_stats(rs):
    ya = [r for r in rs if r["y"] == 1]; yc = [r for r in rs if r["y"] == 0]
    ea = np.mean([r["pred"] != 1 for r in ya]) if ya else np.nan; ec = np.mean([r["pred"] != 0 for r in yc]) if yc else np.nan
    return np.mean([r["pred"] != r["y"] for r in rs]), ea, ec, np.nanmean([ea, ec])
boot = []
primary_study = {i: (sorted(set(ver[ids[i]]["verified_studies"].split(";")) - {""}) or sorted(studies[i]) or ["none"])[0] for i in y}
for (sch, m), rs in sorted(prim.items()):
    for variant in ("confirmatory", "all"):
        R = [r for r in rs if not (variant == "confirmatory" and r["rule_dev"] and m in RULES)]
        if variant == "all" and m not in RULES: continue
        if not R: continue
        err, ea, ec, be = pooled_stats(R)
        grp_rows = defaultdict(list)
        for r in R: grp_rows[primary_study[pos[r["id"]]]].append(r)
        keys = list(grp_rows); bs = []
        for _ in range(2000):
            samp = [r for k in rng.choice(len(keys), len(keys)) for r in grp_rows[keys[k]]]
            bs.append(pooled_stats(samp)[3])
        wl = 1.96
        n = len(R); k = sum(r["pred"] != r["y"] for r in R); ph = k / n
        wilson = ((ph + wl**2 / (2 * n) - wl * np.sqrt(ph * (1 - ph) / n + wl**2 / (4 * n**2))) / (1 + wl**2 / n), (ph + wl**2 / (2 * n) + wl * np.sqrt(ph * (1 - ph) / n + wl**2 / (4 * n**2))) / (1 + wl**2 / n))
        boot.append(dict(scheme=sch, method=m + ("_retro_all" if variant == "all" else ""), n=n, error_all=err, err_anion=ea, err_cation=ec, balanced_error=be,
                         balanced_boot_lo=float(np.nanpercentile(bs, 2.5)), balanced_boot_hi=float(np.nanpercentile(bs, 97.5)), wilson_lo_naive=wilson[0], wilson_hi_naive=wilson[1],
                         n_study_clusters=len(keys)))
write_tsv("pooled_summary.tsv", boot)

# E3 curve summary
c3 = []
for t in (0.90, 0.70, 0.50, 0.40, 0.30):
    for m in METHODS:
        R = [r for r in e3 if r["threshold"] == t and r["method"] == m and not (r["rule_dev"] and m in RULES)]
        if not R: continue
        ya = [r for r in R if r["y"] == 1]; yc = [r for r in R if r["y"] == 0]
        ea = np.mean([r["pred"] != 1 for r in ya]) if ya else None; ec = np.mean([r["pred"] != 0 for r in yc]) if yc else None
        c3.append(dict(threshold=t, method=m, n=len(R), error_all=np.mean([r["pred"] != r["y"] for r in R]), err_anion=ea, err_cation=ec,
                       balanced_error=(0.5 * (ea + ec) if ea is not None and ec is not None else None), n_abstain=sum(r["pred"] == -1 for r in R)))
write_tsv("e3_curve.tsv", c3)

# error vs nearest identity (pooled E1+E2 predictions), bins
bins = [(-1, 0.25), (0.25, 0.30), (0.30, 0.40), (0.40, 0.50), (0.50, 0.70), (0.70, 1.01)]
ebin = []
for sch in ("E1", "E2"):
    for m in METHODS:
        R0 = [r for r in preds if r["scheme"] == sch and r["method"] == m and not (r["rule_dev"] and m in RULES)]
        for lo, hi in bins:
            R = [r for r in R0 if lo <= r["nearest_identity"] < hi]
            if R: ebin.append(dict(scheme=sch, method=m, bin=f"{lo}-{hi}", n=len(R), error_all=float(np.mean([r["pred"] != r["y"] for r in R])),
                                   n_anion=sum(r["y"] == 1 for r in R), n_cation=sum(r["y"] == 0 for r in R)))
write_tsv("error_by_distance.tsv", ebin)

# C1 earns its place (E1 supported folds)
fs = [r for r in fold_rows if r["config"] == "primary" and r["scheme"] == "E1" and r["balanced_error"] is not None]
earn = dict(supported_two_class_folds=len({r["fold"] for r in fs}))
if fs:
    pooled = {r["method"]: r for r in boot if r["scheme"] == "E1"}
    base = {m: pooled[m]["balanced_error"] for m in ("B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4") if m in pooled}
    bestb = min(base, key=base.get)
    cfold = {r["fold"]: r["balanced_error"] for r in fs if r["method"] == "C1"}; bfold = {r["fold"]: r["balanced_error"] for r in fs if r["method"] == bestb}
    worse = sum(cfold[f] > bfold[f] for f in cfold if f in bfold); n = sum(f in bfold for f in cfold)
    earn.update(best_baseline=bestb, best_baseline_bal_err=base[bestb], c1_bal_err=pooled["C1"]["balanced_error"], folds_c1_worse=worse, folds_compared=n,
                earns_place=bool(pooled["C1"]["balanced_error"] <= base[bestb] - 0.05 and worse <= n / 2))
# G5
nonc = [r for r in preds if r["scheme"] == "E1" and r["method"] == "B1" and r["lineage"] not in ("Cryptista", "Viridiplantae")]
earn["G5_n_outside_two_clades"] = len(nonc); earn["G5_anion"] = sum(r["y"] == 1 for r in nonc); earn["G5_cation"] = sum(r["y"] == 0 for r in nonc)
earn["G5_reduces_to_known_contrast"] = bool(len(nonc) < 15 or earn["G5_anion"] < 5 or earn["G5_cation"] < 5)
(ROOT / "c1_and_g5.json").write_text(json.dumps(earn, indent=1, default=float))

# coverage of unlabelled diversity (support only, no predicted labels)
cov = []
Pidx = sorted(y)
for i, k in enumerate(ids):
    sims = [ident("linsi", i, j) for j in Pidx if j != i and grp[j] != grp[i]] if i in y else [ident("linsi", i, j) for j in Pidx]
    cov.append(dict(id=k, in_P=int(i in y), lineage=lineage[k], chr_group=catalogue_group.get(k, ""), max_identity_to_P=round(max(sims), 4) if sims else -1,
                    n_P_ge40=sum(s >= 0.40 for s in sims), n_P_ge30=sum(s >= 0.30 for s in sims)))
write_tsv("coverage.tsv", cov)

# potassium descriptive
kd = []
for r in VER:
    if r["is_potassium"] == "1":
        i = pos[r["id"]]; others = [j for j in Pidx if j != i and grp[j] != grp[i]]
        sims = np.array([ident("linsi", i, j) for j in others]); j = others[int(np.argmax(sims))]
        A = ALN["linsi"]; nm = NUMB["linsi"]
        kd.append(dict(id=r["id"], symbol=r["symbol"], status=r["status"], nearest_P=ids[j], nearest_P_label=("anion" if y[j] == 1 else "cation"), nearest_identity=round(float(sims.max()), 4),
                       M1_residue90=A[i, nm[90]], M2_acidic_count=sum(A[i, nm[p]] in ACID for p in (83, 90, 97, 101, 123, 253))))
write_tsv("potassium_descriptive.tsv", kd)
(ROOT / "runtime.json").write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(), python=sys.version, numpy=np.__version__, sklearn=sklearn.__version__,
        seed=SEED, protocol="protocol/selectivity_transfer.md", n_pred_rows=len(preds)), indent=1))
print("done", len(preds), "primary prediction rows")
