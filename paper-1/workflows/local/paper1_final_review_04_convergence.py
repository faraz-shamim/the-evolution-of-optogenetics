"""Step 4: count scikit-learn convergence warnings in the logistic-regression fits of E1 (primary), which the archived run suppressed."""
import sys, json, warnings
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import paper1_final_review_lib as L
from sklearn.exceptions import ConvergenceWarning
import sklearn.linear_model as lm
cnt = dict(fits=0, nonconverged=0)
orig = lm.LogisticRegression.fit
def fit(self, X, y, *a, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); r = orig(self, X, y, *a, **k)
    cnt["fits"] += 1; cnt["nonconverged"] += any(issubclass(x.category, ConvergenceWarning) for x in w); return r
lm.LogisticRegression.fit = fit; L.LogisticRegression.fit = fit
y, grp, studies = L.build(L.label_set("P"))
L.run_folds(L.e1_folds(y, grp), y)
print(cnt); json.dump(cnt, open(L.OUT / "lr_convergence_E1.json", "w"))
