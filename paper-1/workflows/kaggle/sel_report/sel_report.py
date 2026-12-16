"""Selectivity paper, step 4: pooled sensitivity summaries, diagnostics and the four principal figures. Kaggle only.
Reads outputs of the label, alignment and evaluation jobs. No new modelling choices: every number is a summary of
predictions already produced under protocol/selectivity_transfer.md + Amendment 1."""
import csv, json, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

ROOT, INP = Path("/kaggle/working"), Path("/kaggle/input")
if not ROOT.is_dir() or not INP.is_dir(): raise SystemExit("Run this experiment on Kaggle.")
def find(name):
    h = list(INP.rglob(name)); assert len(h) == 1, (name, h); return h[0]
def rd(name): return list(csv.DictReader(open(find(name), encoding="utf-8"), delimiter="\t"))
def wr(name, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (ROOT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
fl = lambda x: None if x in ("", "None", None) else float(x)

PRIM, SENS = rd("predictions_primary.tsv"), rd("predictions_sensitivity.tsv")
E3, E4, COV = rd("e3_identity_pruned.tsv"), rd("e4_random_predictions.tsv"), rd("coverage.tsv")
VER = {r["id"]: r for r in rd("verified_labels.tsv")}
LIN = {r["id"]: r for r in rd("lineage.tsv")}
for k, r in LIN.items():
    if "contamination" in r["species"].lower(): r["lineage"] = "unassigned"
METHODS = ["B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4", "C1"]; RULES = ("B3_M1", "B3_M2", "B3_M2b")
NAMES = {"B1": "Nearest neighbour", "B2": "Weighted homology", "B3_M1": "Rule M1 (Glu90)", "B3_M2": "Rule M2 (pore Glu)", "B3_M2b": "Rule M2b (83/97/101)", "B4": "Single column (training)", "C1": "Logistic regression"}
def conf(rows, m): return [r for r in rows if not (m in RULES and r["rule_dev"] == "1")]
def stats(rs):
    ya = [r for r in rs if r["y"] == "1"]; yc = [r for r in rs if r["y"] == "0"]
    ea = np.mean([r["pred"] != "1" for r in ya]) if ya else np.nan; ec = np.mean([r["pred"] != "0" for r in yc]) if yc else np.nan
    return dict(n=len(rs), n_anion=len(ya), n_cation=len(yc), error=float(np.mean([r["pred"] != r["y"] for r in rs])) if rs else np.nan, err_anion=ea, err_cation=ec,
                balanced=float(np.nanmean([ea, ec])) if rs else np.nan)

# ---- pooled by config x scheme x method ----
cfg_rows = []
allp = [dict(r, config="primary") for r in PRIM] + SENS
keys = sorted({(r["config"], r["scheme"]) for r in allp})
for cfg, sch in keys:
    for m in METHODS:
        rs = conf([r for r in allp if r["config"] == cfg and r["scheme"] == sch and r["method"] == m], m)
        if rs: cfg_rows.append(dict(config=cfg, scheme=sch, method=m, **stats(rs)))
        if m in RULES:
            ra = [r for r in allp if r["config"] == cfg and r["scheme"] == sch and r["method"] == m]
            if ra: cfg_rows.append(dict(config=cfg, scheme=sch, method=m + "_retro_all", **stats(ra)))
wr("pooled_by_config.tsv", cfg_rows)

# per-lineage E1 (primary) by method
lin_rows = []
for L in sorted({r["fold"] for r in PRIM if r["scheme"] == "E1"}):
    for m in METHODS:
        rs = conf([r for r in PRIM if r["scheme"] == "E1" and r["fold"] == L and r["method"] == m], m)
        if rs: lin_rows.append(dict(lineage=L, method=m, mean_nearest_identity=float(np.mean([float(r["nearest_identity"]) for r in rs])), **stats(rs)))
wr("e1_by_lineage.tsv", lin_rows)

# E4 random optimism diagnostic: per-repeat pooled balanced error, averaged
e4rows = []
for m in METHODS:
    reps = defaultdict(list)
    for r in E4:
        if r["method"] == m and not (m in RULES and r["rule_dev"] == "1"): reps[r["rep"]].append(r)
    b = [stats(v)["balanced"] for v in reps.values()]; e = [stats(v)["error"] for v in reps.values()]
    e4rows.append(dict(method=m, repeats=len(b), balanced_mean=float(np.mean(b)), balanced_sd=float(np.std(b)), balanced_min=float(np.min(b)), balanced_max=float(np.max(b)), error_mean=float(np.mean(e))))
wr("e4_pooled.tsv", e4rows)

# ---- B4 ties: replicate selection on E1 training sets ----
aln = {}
for part in find("linsi.faa").read_text().split(">")[1:]:
    t, *s = part.splitlines(); aln[t.strip()] = "".join(s).upper()
num = {int(r["alignment_column_0based"]): int(r["crchr2_position"]) for r in rd("crchr2_numbering_linsi.tsv")}
dup = {r["id"]: r["group95"] for r in rd("duplicate_groups.tsv")}
P = {k: (1 if v["label"] == "anion" else 0) for k, v in VER.items() if v["status"] in ("verified_E", "verified_S") and v["engineered"] != "1"}
ties = []
for L in sorted({LIN[k]["lineage"] for k in P} - {"unassigned"}):
    te = [k for k in P if LIN[k]["lineage"] == L]; gt = {dup[k] for k in te}
    tr = [k for k in P if k not in te and dup[k] not in gt]
    ytr = np.array([P[k] for k in tr]); A = np.array([list(aln[k]) for k in tr]); gap = (A == "-").mean(0); cols = np.where(gap <= 0.20)[0]
    maj = 1 if ytr.sum() * 2 >= len(ytr) else 0; best = []
    for c in cols:
        lk = {}
        for rr in set(A[:, c]):
            mm = ytr[A[:, c] == rr]; lk[rr] = 1 if mm.sum() * 2 > len(mm) else (0 if mm.sum() * 2 < len(mm) else maj)
        pr = np.array([lk[rr] for rr in A[:, c]]); best.append(np.mean([(pr[ytr == k2] == k2).mean() for k2 in (0, 1)]))
    best = np.array(best); mx = best.max(); tied = cols[best >= mx - 1e-12]
    ties.append(dict(lineage=L, n_train=len(tr), n_candidate_columns=len(cols), best_training_balanced_accuracy=round(float(mx), 4), n_tied_columns=len(tied),
                     chosen_column=int(tied.min()), chosen_crchr2_position=num.get(int(tied.min()), "none"), includes_col286=int(286 in tied),
                     tied_crchr2_positions=";".join(str(num.get(int(c), "ins")) for c in tied[:25])))
wr("b4_ties.tsv", ties)

# ---- motif composition ----
pos_cols = {p: [c for c, q in num.items() if q == p][0] for p in (83, 90, 97, 101, 123, 134, 253)}
mt = []
for p, c in pos_cols.items():
    for cls in ("anion", "cation"):
        cnt = Counter(aln[k][c] for k in P if VER[k]["label"] == cls)
        mt.append(dict(crchr2_position=p, column=c, label=cls, residues=";".join(f"{a}:{n}" for a, n in cnt.most_common()), acidic_fraction=round(sum(n for a, n in cnt.items() if a in "DE") / sum(cnt.values()), 3)))
wr("motif_composition.tsv", mt)
mtl = []
for L in sorted({LIN[k]["lineage"] for k in P}):
    for cls in ("anion", "cation"):
        ks = [k for k in P if LIN[k]["lineage"] == L and VER[k]["label"] == cls]
        if ks: mtl.append(dict(lineage=L, label=cls, n=len(ks), pos134=";".join(f"{a}:{n}" for a, n in Counter(aln[k][pos_cols[134]] for k in ks).most_common()),
                               pos123=";".join(f"{a}:{n}" for a, n in Counter(aln[k][pos_cols[123]] for k in ks).most_common()),
                               pos90=";".join(f"{a}:{n}" for a, n in Counter(aln[k][pos_cols[90]] for k in ks).most_common())))
wr("motif_by_lineage.tsv", mtl)

# ---- EXPLORATORY, NOT PRE-SPECIFIED: counterion-position rule (acidic residue at CrChR2 position 123 -> cation) ----
# Source of the rule: published observation (Govorunova 2021, mBio, paragraph 2), not fit to these data. Tabulated per lineage,
# with rule-development proteins flagged. It is not a baseline, enters no gate, and is not used in any claim of out-of-lineage transfer.
cx = []
for L in sorted({LIN[k]["lineage"] for k in P}):
    for cls in ("anion", "cation"):
        ks = [k for k in P if LIN[k]["lineage"] == L and VER[k]["label"] == cls]
        if not ks: continue
        pr = {k: (0 if aln[k][pos_cols[123]] in "DE" else 1) for k in ks}; yv = 1 if cls == "anion" else 0
        nd = [k for k in ks if VER[k]["rule_development"] != "1"]
        cx.append(dict(lineage=L, label=cls, n=len(ks), n_correct=sum(1 for k in ks if pr[k] == yv), n_non_development=len(nd),
                       n_correct_non_development=sum(1 for k in nd if pr[k] == yv), residues_pos123=";".join(f"{a}:{n}" for a, n in Counter(aln[k][pos_cols[123]] for k in ks).most_common())))
wr("exploratory_counterion123_by_lineage.tsv", cx)

# ---- coverage by lineage ----
cov_rows = []
for L in sorted({r["lineage"] for r in COV} | set()):
    pass
COVL = defaultdict(list)
for r in COV: COVL[LIN[r["id"]]["lineage"]].append(r)
for L, rs in sorted(COVL.items(), key=lambda kv: -len(kv[1])):
    nonp = [float(r["max_identity_to_P"]) for r in rs if r["in_P"] == "0"]
    cand = [r for r in rs if VER.get(r["id"], {}).get("status") not in (None,)]
    cov_rows.append(dict(lineage=L, domains=len(rs), P_anion=sum(1 for r in rs if r["in_P"] == "1" and VER[r["id"]]["label"] == "anion"),
                         P_cation=sum(1 for r in rs if r["in_P"] == "1" and VER[r["id"]]["label"] == "cation"),
                         candidate_not_in_P=sum(1 for r in rs if r["in_P"] == "0" and r["id"] in VER), non_P=len(nonp),
                         median_max_identity=round(float(np.median(nonp)), 3) if nonp else "", n_ge40=sum(v >= 0.40 for v in nonp), n_ge30=sum(v >= 0.30 for v in nonp),
                         share_ge40=round(sum(v >= 0.40 for v in nonp) / len(nonp), 4) if nonp else "", share_ge30=round(sum(v >= 0.30 for v in nonp) / len(nonp), 4) if nonp else ""))
wr("coverage_by_lineage.tsv", cov_rows)
nonp_all = np.array([float(r["max_identity_to_P"]) for r in COV if r["in_P"] == "0"])
wr("coverage_overall.tsv", [dict(threshold=t, n=int((nonp_all >= t).sum()), share=round(float((nonp_all >= t).mean()), 4), total_non_P=len(nonp_all)) for t in (0.25, 0.30, 0.40, 0.50, 0.70)])

# =================== figures ===================
BLUE, ORANGE, AQUA, VIOLET, GRAY, DGRAY, LGRAY = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#8a8a8a", "#3a3a3a", "#d9d9d9"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666", "axes.linewidth": .6,
                     "xtick.color": "#444", "ytick.color": "#444", "axes.labelcolor": "#222", "pdf.fonttype": 42, "figure.dpi": 150})
def save(fig, name):
    fig.savefig(ROOT / f"{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(ROOT / f"{name}.pdf", bbox_inches="tight"); plt.close(fig)

# Figure 1: audited coverage
order = [r for r in cov_rows if r["lineage"] != "unassigned"][:8] + [r for r in cov_rows if r["lineage"] == "unassigned"]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1.5, 1], "wspace": .08}, sharey=True)
ys = np.arange(len(order))[::-1]
for y, r in zip(ys, order):
    left = 0
    for key, col in (("P_anion", BLUE), ("P_cation", ORANGE), ("candidate_not_in_P", GRAY)):
        w = r[key]
        if w: a.barh(y, w, left=left, color=col, height=.62, edgecolor="white", linewidth=1.0)
        if w >= 12: a.text(left + w / 2, y, str(w), ha="center", va="center", color="white", fontsize=6.3, fontweight="bold")
        left += w
    rest = r["domains"] - left
    a.barh(y, rest, left=left, color=LGRAY, height=.62, edgecolor="white", linewidth=1.0)
    a.text(r["domains"] + 4, y, f"{r['domains']}", va="center", fontsize=7, color="#444")
a.set_yticks(ys); a.set_yticklabels([r["lineage"] for r in order]); a.set_xlabel("Catalogue domains (complete-domain sheet)")
a.set_xlim(0, 300)
from matplotlib.patches import Patch
a.legend(handles=[Patch(color=BLUE, label="Verified anion"), Patch(color=ORANGE, label="Verified cation"), Patch(color=GRAY, label="Candidate label, not verified / group-level"), Patch(color=LGRAY, label="No experimental class label used")],
         frameon=False, fontsize=6.5, loc="lower right", handlelength=1)
for y, r in zip(ys, order):
    if r["median_max_identity"] != "":
        b.plot([r["share_ge40"] * 100], [y], "o", color=DGRAY, ms=5)
        b.text(r["share_ge40"] * 100 + 4, y, f"{int(100 * r['n_ge40'] / r['non_P'] + 0.5)}%  (n={r['non_P']})", va="center", fontsize=6.8, color="#444")
b.set_xlim(0, 135); b.set_xticks([0, 25, 50, 75, 100]); b.set_xlabel("Unlabelled domains with ≥40% identity\nto a verified protein (%)"); b.grid(axis="x", color="#eee", lw=.6); b.tick_params(axis="y", length=0)
save(fig, "figure1_coverage")

# Figure 2: held-out performance vs baselines
fig = plt.figure(figsize=(8.0, 3.7)); gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1], wspace=.62)
a = fig.add_subplot(gs[0]); disp = ["B1", "B2", "B3_M1", "B3_M2", "B3_M2b", "B4", "C1"]
lab = ["NN", "WH", "M1", "M2", "M2b", "Col", "LR"]
pool = {(r["scheme"], r["method"]): r for r in cfg_rows if r["config"] == "primary"}
e4 = {r["method"]: r for r in e4rows}
x = np.arange(len(disp))
for i, m in enumerate(disp):
    a.plot(i - .18, e4[m]["balanced_mean"], "o", mfc="white", mec=GRAY, ms=5.5, mew=1.2, label="Random split (optimism diagnostic)" if i == 0 else None)
    a.plot(i - .06, pool[("E2", m)]["balanced"], "s", color=AQUA, ms=5, label="Leave-study-out" if i == 0 else None)
    a.plot(i + .06, pool[("E5", m)]["balanced"], "^", color=ORANGE, ms=5.5, label="Leave-sequence-cluster-out" if i == 0 else None)
    a.plot(i + .18, pool[("E1", m)]["balanced"], "o", color=BLUE, ms=5.5, label="Leave-lineage-out (primary)" if i == 0 else None)
    a.text(i + .30, pool[("E1", m)]["balanced"], f"{pool[('E1', m)]['balanced']:.2f}", ha="left", va="center", fontsize=6.0, color=BLUE)
a.axhline(.5, color="#bbb", lw=.7, ls=(0, (3, 3))); a.text(len(disp) - .45, .53, "chance", fontsize=6.3, color="#888", ha="right")
a.set_xticks(x); a.set_xticklabels(lab, fontsize=7.5); a.set_ylabel("Balanced error (pooled held-out proteins)"); a.set_ylim(0, 1.0); a.grid(axis="y", color="#eee", lw=.6)
a.legend(frameon=False, fontsize=6.2, loc="upper left", ncol=1, bbox_to_anchor=(0.0, 1.02))
# heatmaps
lins = [r for r in sorted({x["lineage"] for x in lin_rows}, key=lambda L: -sum(1 for r in PRIM if r["scheme"] == "E1" and r["fold"] == L and r["method"] == "B1"))]
gh = gs[1].subgridspec(1, 2, wspace=.08)
cm = LinearSegmentedColormap.from_list("v", ["#f4f1fd", "#6a4ce2"])
R = {(r["lineage"], r["method"]): r for r in lin_rows}
sel = ["B1", "B3_M2", "B4", "C1"]; sl = ["NN", "M2", "Col", "LR"]
for k, (key, ttl, nkey) in enumerate((("err_anion", "Anion error", "n_anion"), ("err_cation", "Cation error", "n_cation"))):
    h = fig.add_subplot(gh[k])
    for yi, L in enumerate(lins):
        for xi, m in enumerate(sel):
            r = R.get((L, m)); v = None if r is None else r[key]
            if v is None or (isinstance(v, float) and np.isnan(v)) or r[nkey] == 0:
                h.add_patch(plt.Rectangle((xi - .5, yi - .5), 1, 1, fc="#fafafa", ec="white", lw=1.5)); h.text(xi, yi, "–", ha="center", va="center", fontsize=6.5, color="#aaa"); continue
            h.add_patch(plt.Rectangle((xi - .5, yi - .5), 1, 1, fc=cm(float(v)), ec="white", lw=1.5))
            h.text(xi, yi, f"{float(v):.2f}", ha="center", va="center", fontsize=6.4, color="white" if float(v) > .55 else "#222")
    h.set_xlim(-.5, len(sel) - .5); h.set_ylim(len(lins) - .5, -.5); h.set_xticks(range(len(sel))); h.set_xticklabels(sl, fontsize=6.4); h.set_title(ttl, fontsize=7.5)
    h.set_yticks(range(len(lins)))
    if k == 0: h.set_yticklabels([f"{L} ({R[(L,'B1')]['n_anion']}/{R[(L,'B1')]['n_cation']})" for L in lins], fontsize=6.4)
    else: h.set_yticklabels([])
    h.tick_params(length=0); [s.set_visible(False) for s in h.spines.values()]; h.xaxis.tick_top()
save(fig, "figure2_performance")

# Figure 3: error vs distance
c3 = rd("e3_curve.tsv"); eb = rd("error_by_distance.tsv")
fig, axs = plt.subplots(1, 3, figsize=(8.6, 3.0), gridspec_kw={"wspace": .55})
a = axs[0]; th = [0.9, 0.7, 0.5, 0.4, 0.3]; xs = np.arange(len(th))
for m, col, ls, nm in (("B1", BLUE, "-", "NN"), ("B4", ORANGE, "-", "Col"), ("C1", AQUA, "-", "LR"), ("B3_M2", GRAY, "--", "M2")):
    ys_ = [float(r["balanced_error"]) for t in th for r in c3 if r["method"] == m and float(r["threshold"]) == t]
    a.plot(xs, ys_, ls, color=col, lw=1.6, marker="o", ms=3.5); a.text(xs[-1] + .12, ys_[-1] + {"NN": -.012, "Col": .018, "LR": 0, "M2": -.018}[nm], nm, color=col if col != GRAY else "#555", fontsize=6.8, va="center")
a.set_xticks(xs); a.set_xticklabels([f"{int(t*100)}" for t in th]); a.set_xlabel("Training proteins above this\nidentity (%) removed", fontsize=7); a.set_ylabel("Balanced error (leave-one-out)"); a.set_ylim(0, .6); a.set_xlim(-.2, len(th) - .1 + .45); a.grid(axis="y", color="#eee", lw=.6)
b = axs[1]; bins = ["-1-0.25", "0.25-0.3", "0.3-0.4", "0.4-0.5", "0.5-0.7", "0.7-1.01"]; bl = ["<25", "25–30", "30–40", "40–50", "50–70", "≥70"]
from matplotlib.lines import Line2D
for m, col, nm, off in (("B1", BLUE, "NN", -.15), ("B4", ORANGE, "Col", 0), ("C1", AQUA, "LR", .15)):
    for sch, fc in (("E1", col), ("E2", "white")):
        pts = []
        for i, bn in enumerate(bins):
            rs = [r for r in eb if r["method"] == m and r["bin"] == bn and r["scheme"] == sch]
            n = sum(int(r["n"]) for r in rs)
            if n: pts.append((i + off, sum(float(r["error_all"]) * int(r["n"]) for r in rs) / n))
        b.plot([p[0] for p in pts], [p[1] for p in pts], "o", mfc=fc, mec=col, color=col, ms=4.5, mew=1.0)
    if m == "B1":
        for i, bn in enumerate(bins):
            n1 = sum(int(r["n"]) for r in eb if r["method"] == "B1" and r["bin"] == bn and r["scheme"] == "E1"); n2 = sum(int(r["n"]) for r in eb if r["method"] == "B1" and r["bin"] == bn and r["scheme"] == "E2")
            b.text(i, -.115, f"{n1}\n{n2}", ha="center", va="center", fontsize=5.8, color="#666", linespacing=1.1)
b.text(-.9, -.115, "events:\nlineage\nstudy", ha="right", va="center", fontsize=5.2, color="#666", linespacing=1.1)
b.set_xticks(range(len(bins))); b.set_xticklabels(bl, fontsize=6.0, rotation=35, ha="right"); b.set_xlabel("Identity to nearest training\nprotein (%)", fontsize=7, labelpad=14); b.set_ylabel("Error (all test events)"); b.set_ylim(-.18, 1.0); b.set_yticks([0, .25, .5, .75, 1.0]); b.grid(axis="y", color="#eee", lw=.6)
b.legend(handles=[Line2D([], [], marker="o", ls="", color=BLUE, label="NN"), Line2D([], [], marker="o", ls="", color=ORANGE, label="Col"), Line2D([], [], marker="o", ls="", color=AQUA, label="LR"),
                  Line2D([], [], marker="o", ls="", mfc="#777", mec="#777", label="leave-lineage-out"), Line2D([], [], marker="o", ls="", mfc="white", mec="#777", label="leave-study-out")], frameon=False, fontsize=5.8, loc="upper right", handletextpad=.2, borderaxespad=.1)
c = axs[2]
c.hist(nonp_all * 100, bins=np.arange(15, 105, 5), color=LGRAY, edgecolor="white")
c.axvline(40, color=DGRAY, lw=1, ls="--"); c.text(41.5, c.get_ylim()[1] * .92, f"{(nonp_all>=0.40).mean()*100:.0f}% of\n{len(nonp_all)} domains\n≥40%", fontsize=6.5, color="#444", va="top")
c.set_xlabel("Maximum identity to a\nverified protein (%)", fontsize=7); c.set_ylabel("Unlabelled catalogue domains")
for ax_, t in zip(axs, "abc"): ax_.text(-.02, 1.07, t, transform=ax_.transAxes, fontsize=9, fontweight="bold")
save(fig, "figure3_distance")

# Figure 4: sensitivity
cfgs = [("primary", "Primary"), ("dup90", "Duplicate group 90%"), ("dup99", "Duplicate group 99%"), ("labels_E_only", "Own-measurement labels only"), ("labels_catalogue_trust", "Catalogue-trust labels (+unverified)"),
        ("labels_with_group_level", "Verified + group-level"), ("no_potassium", "Without potassium"), ("labels_noKH", "Without K+ and H+ subclasses"), ("align_auto", "Alignment: MAFFT --auto"), ("b2_floor015", "B2 floor 0.15"), ("b2_floor025", "B2 floor 0.25")]
drops = sorted({r["config"] for r in SENS if r["config"].startswith("drop_study")})
DROPNAME = {"10.1038/srep43358": "Govorunova 2017"}
cfgs += [(d, "Drop study: " + DROPNAME.get(d.replace("drop_study_", ""), d.replace("drop_study_", "")[:28])) for d in drops]
pc = {(r["config"], r["scheme"], r["method"]): r for r in cfg_rows}
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True, gridspec_kw={"wspace": .06, "width_ratios": [1, 1]})
yy = np.arange(len(cfgs))[::-1]
for ax_, (title, getter) in zip((a, b), (("Leave-lineage-out balanced error, pooled", lambda c_, m: pc.get((c_, "E1", m), {}).get("balanced")),
                                           ("Cation error when the green-algal lineage is withheld", None))):
    pass
for y, (cid, nm) in zip(yy, cfgs):
    for m, col, off in (("B1", BLUE, .22), ("B3_M2", GRAY, .07), ("B4", ORANGE, -.07), ("C1", AQUA, -.22)):
        r = pc.get((cid, "E1", m)); 
        if r and not np.isnan(r["balanced"]): a.plot(r["balanced"], y + off, "o", color=col, ms=3.8)
vir = {(r["config"], r["method"]): r for r in PRIM if False}
VIR = defaultdict(lambda: defaultdict(list))
for r in allp:
    if r["scheme"] == "E1" and r["fold"] == "Viridiplantae" and r["y"] == "0" and not (r["method"] in RULES and r["rule_dev"] == "1"): VIR[(r["config"], r["method"])]["e"].append(r["pred"] != "0")
for y, (cid, nm) in zip(yy, cfgs):
    for m, col, off in (("B1", BLUE, .22), ("B3_M2", GRAY, .07), ("B4", ORANGE, -.07), ("C1", AQUA, -.22)):
        v = VIR.get((cid, m), {}).get("e")
        if v: b.plot(np.mean(v), y + off, "o", color=col, ms=3.8)
a.set_yticks(yy); a.set_yticklabels([n for _, n in cfgs], fontsize=6.4); a.set_xlim(-.02, 1.02); b.set_xlim(-.02, 1.02)
a.set_xlabel("Balanced error, lineage-out (pooled)"); b.set_xlabel("Error on green-algal cation channels\n(Viridiplantae withheld)")
for ax_ in (a, b): ax_.grid(axis="x", color="#eee", lw=.6); ax_.tick_params(axis="y", length=0)
from matplotlib.lines import Line2D
b.legend(handles=[Line2D([], [], marker="o", ls="", color=c_, label=l) for c_, l in ((BLUE, "NN"), (GRAY, "M2"), (ORANGE, "Col"), (AQUA, "LR"))], frameon=True, framealpha=1, edgecolor="white", fontsize=6.5, loc="center", bbox_to_anchor=(0.5, 0.5), ncol=2)
save(fig, "figure4_sensitivity")
print("done")
