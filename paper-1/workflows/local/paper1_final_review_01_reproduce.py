"""Step 1: reproduce the archived primary E1 predictions with the local environment before any new analysis."""
import sys, json, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from paper1_final_review_lib import *
import sklearn, numpy
t0 = time.time()
P0 = label_set("P"); y, grp, studies = build(P0)
folds = e1_folds(y, grp)
rows, _ = run_folds(folds, y)
arch = [r for r in read_tsv(R / "kaggle_eval/predictions_primary.tsv") if r["scheme"] == "E1"]
A = {(r["method"], r["id"]): r for r in arch}
mism = []; n = 0
for r in rows:
    k = (r["method"], r["id"]); a = A[k]; n += 1
    if int(a["pred"]) != r["pred"] or abs(float(a["nearest_identity"]) - r["nearest_identity"]) > 1e-4 or a["fold"] != r["fold"]: mism.append((k, a["pred"], r["pred"]))
print("rows compared", n, "archived rows", len(arch), "mismatches", len(mism), "seconds", round(time.time() - t0))
print(mism[:10])
json.dump(dict(rows_compared=n, archived_rows=len(arch), mismatches=len(mism), numpy=numpy.__version__, sklearn=sklearn.__version__), open(OUT / "reproduction_check.json", "w"), indent=1)
