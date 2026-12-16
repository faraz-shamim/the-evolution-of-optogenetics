"""Paper 1 (selectivity): local re-implementation of the frozen evaluation functions for the final-review sensitivity analyses.

predict_all, run-scheme logic, label sets and summaries are copied verbatim from workflows/kaggle/sel_eval/sel_eval.py
(only the input paths differ). Nothing in results/selectivity/kaggle_eval is overwritten; all new outputs go to
results/selectivity/final_review/."""
import csv, json, warnings
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/selectivity"
OUT = R / "final_review"; OUT.mkdir(exist_ok=True)
def read_tsv(p):
    with open(p, encoding="utf-8") as f: return list(csv.DictReader(f, delimiter="\t"))
def write_tsv(name, rows):
    if not rows: rows = [dict(empty="")]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (OUT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows)

LIN_ROWS = read_tsv(R / "kaggle_align/lineage.tsv")
ids = [r["id"] for r in LIN_ROWS]; N = len(ids); pos = {k: i for i, k in enumerate(ids)}
lineage = {r["id"]: ("unassigned" if "contamination" in r["species"].lower() else r["lineage"]) for r in LIN_ROWS}
lin_row = {r["id"]: r for r in LIN_ROWS}
dups = {r["id"]: r for r in read_tsv(R / "kaggle_align/duplicate_groups.tsv")}
clus = {r["id"]: r["cluster40"] for r in read_tsv(R / "kaggle_align/clusters_40.tsv")}
IDM = {"linsi": np.load(R / "kaggle_align/identity_linsi.npz")["identity"]}
def fasta(p):
    d = {}
    for part in Path(p).read_text().split(">")[1:]:
        t, *s = part.splitlines(); d[t.strip()] = "".join(s).upper()
    return d
_f = fasta(R / "kaggle_align/linsi.faa")
ALN = {"linsi": np.array([list(_f[k]) for k in ids])}
NUMB = {"linsi": {int(r["crchr2_position"]): int(r["alignment_column_0based"]) for r in read_tsv(R / "kaggle_align/crchr2_numbering_linsi.tsv")}}
VER = read_tsv(R / "dataset_verified/verified_labels.tsv")
ver = {r["id"]: r for r in VER}

def label_set(kind, extra_exclude=()):
    out = {}
    for r in VER:
        if r["engineered"] == "1": continue
        st = r["status"]
        ok = {"P": st in ("verified_E", "verified_S"), "E": st == "verified_E", "withG": st in ("verified_E", "verified_S", "group_level"),
              "noKH": st in ("verified_E", "verified_S") and r["is_potassium"] != "1" and r["is_proton"] != "1",
              "trust": st in ("verified_E", "verified_S", "unverified"),
              "noK": st in ("verified_E", "verified_S") and r["is_potassium"] != "1"}[kind]
        if ok and r["label"] in ("anion", "cation") and r["id"] not in extra_exclude: out[r["id"]] = 1 if r["label"] == "anion" else 0
    return out

ACID = set("DE")
METHODS = ["B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4", "C1"]
RULES = ("B3_M1", "B3_M2", "B3_M2b")
SEED = 20261215

def ident(a, i, j):
    v = IDM[a][i, j]; return -1.0 if np.isnan(v) else float(v)

def predict_all(a, tr, te, y, params):
    ytr = np.array([y[i] for i in tr]); out = {m: [] for m in METHODS}
    floor = params.get("b2_floor", 0.20)
    near = {}
    for t in te:
        sims = np.array([ident(a, t, j) for j in tr]); near[t] = (sims.max() if len(sims) else -1.0, sims)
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
    nm = NUMB[a]; A = ALN[a]
    def acidic(t, p): return A[t, nm[p]] in ACID if p in nm else False
    for t in te:
        m1 = 0 if acidic(t, 90) else 1
        cnt = sum(acidic(t, p) for p in (83, 90, 97, 101, 123, 253))
        out["B3_M1"].append((m1, near[t][0], ""))
        out["B3_M2"].append((0 if cnt >= 3 else 1, near[t][0], str(cnt)))
        c2 = sum(acidic(t, p) for p in (83, 97, 101))
        out["B3_M2b"].append((0 if c2 >= 2 else 1, near[t][0], str(c2)))
    Atr = A[tr]; gapfrac = (Atr == "-").mean(0); cols = np.where(gapfrac <= 0.20)[0]
    maj = 1 if ytr.sum() * 2 > len(ytr) else (0 if ytr.sum() * 2 < len(ytr) else 1)
    best = (-1, None, None); scores = {}
    for c in cols:
        lookup = {}
        for r in set(Atr[:, c]):
            m = ytr[Atr[:, c] == r]; lookup[r] = 1 if m.sum() * 2 > len(m) else (0 if m.sum() * 2 < len(m) else maj)
        pr = np.array([lookup[r] for r in Atr[:, c]])
        ba = np.mean([(pr[ytr == k] == k).mean() for k in (0, 1)])
        scores[int(c)] = (ba, lookup)
        if ba > best[0] + 1e-12: best = (ba, int(c), lookup)
    _, bc, lk = best
    for t in te: out["B4"].append((lk.get(A[t, bc], maj), near[t][0], f"col{bc}"))
    out["_b4_scores"] = scores; out["_b4_maj"] = maj; out["_b4_best"] = best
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

def build(yset, dupkey="group95"):
    y = {pos[k]: v for k, v in yset.items()}
    grp = {i: dups[ids[i]][dupkey] for i in y}
    studies = {i: set(ver[ids[i]]["all_sources"].split(";")) - {"", "NO_DOI_PARSED"} for i in y}
    return y, grp, studies

def e1_folds(y, grp, tr_filter=None, lineages=None):
    """E1 folds (unassigned never a test fold). tr_filter(i) -> False removes a protein from every training set."""
    P = sorted(y); out = []
    for L in sorted({lineage[ids[i]] for i in P} - {"unassigned"}):
        te = [i for i in P if lineage[ids[i]] == L]; gt = {grp[i] for i in te}
        tr = [i for i in P if i not in te and grp[i] not in gt and (tr_filter is None or tr_filter(i, L))]
        out.append((L, te, tr))
    return out

def run_folds(folds, y, params=None, a="linsi"):
    rows = []; extra = {}
    for name, te, tr in folds:
        ok, c = supported(tr, y)
        if not ok: rows.append(dict(fold=name, method="all", note="unsupported")); continue
        res = predict_all(a, tr, te, y, params or {})
        extra[name] = {k: res[k] for k in res if k.startswith("_")}
        for m in METHODS:
            for t, (p, nid, ex) in zip(te, res[m]):
                rows.append(dict(fold=name, method=m, id=ids[t], y=y[t], pred=p, nearest_identity=round(nid, 4), extra=ex, lineage=lineage[ids[t]], rule_dev=int(ver[ids[t]]["rule_development"] == "1")))
    return rows, extra

def class_errors(rs):
    ya = [r for r in rs if r["y"] == 1]; yc = [r for r in rs if r["y"] == 0]
    ea = float(np.mean([r["pred"] != 1 for r in ya])) if ya else None; ec = float(np.mean([r["pred"] != 0 for r in yc])) if yc else None
    be = 0.5 * (ea + ec) if ea is not None and ec is not None else None
    return dict(n=len(rs), n_anion=len(ya), n_cation=len(yc), err_anion=ea, err_cation=ec, balanced_error=be)

def pooled(rows, m, nondev=None):
    rs = [r for r in rows if r["method"] == m]
    if nondev is None: nondev = m in RULES
    if nondev: rs = [r for r in rs if not r["rule_dev"]]
    return class_errors(rs)
