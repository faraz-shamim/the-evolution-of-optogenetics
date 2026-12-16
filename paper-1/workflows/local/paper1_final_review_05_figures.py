"""Step 5: regenerate Figures 1 and 3 from the archived data with corrected axis wording only (no data or style change).
Runs the figure code of workflows/kaggle/sel_report/sel_report.py with local input paths.
usage: python -X utf8 -I paper1_final_review_05_figures.py <outdir> [relabel]"""
import sys, re
from pathlib import Path
here = Path(__file__).resolve(); ROOT = here.parents[2]; R = ROOT / "results/selectivity"
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True); relabel = len(sys.argv) > 2 and sys.argv[2] == "relabel"
src = (ROOT / "workflows/kaggle/sel_report/sel_report.py").read_text(encoding="utf-8")
src = src.replace('ROOT, INP = Path("/kaggle/working"), Path("/kaggle/input")', f'ROOT, INP = Path(r"{out}"), Path(r"{R}")')
src = src.replace('if not ROOT.is_dir() or not INP.is_dir(): raise SystemExit("Run this experiment on Kaggle.")', "")
src = src.replace('def find(name):\n    h = list(INP.rglob(name)); assert len(h) == 1, (name, h); return h[0]',
  'def find(name):\n    h = [p for d in ("kaggle_eval","kaggle_align","dataset_verified") for p in (INP/d).rglob(name)]; assert len(h) == 1, (name, h); return h[0]')
# keep only Figures 1 and 3
a = src.index("# Figure 2: held-out performance"); b = src.index("# Figure 3: error vs distance"); c = src.index("# Figure 4: sensitivity")
src = src[:a] + src[b:c]
# the pre-figure analysis code writes TSVs into out; harmless
if relabel:
    n0 = len(src)
    src = src.replace('b.set_xlabel("Unlabelled domains with ≥40% identity\\nto a verified protein (%)")', 'b.set_xlabel("Domains outside the primary set with\\n≥40% identity to a verified protein (%)")')
    src = src.replace('c.set_ylabel("Unlabelled catalogue domains")', 'c.set_ylabel("Catalogue domains outside\\nthe primary set")')
    src = src.replace('a.set_xlabel("Training proteins above this\\nidentity (%) removed", fontsize=7)', 'a.set_xlabel("Training proteins at or above this\\nidentity (%) removed", fontsize=7)')
    assert "Domains outside the primary set with" in src and "domains outside\\nthe primary set" in src and "at or above this" in src, "relabel patterns not found"
exec(compile(src, "sel_report_figures", "exec"), {"__name__": "__main__", "__file__": str(here)})
print("figures written to", out)
