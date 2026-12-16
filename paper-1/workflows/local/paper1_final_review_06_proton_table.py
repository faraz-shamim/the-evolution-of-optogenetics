"""Step 6: write the proton-flag adjudication table (original catalogue flag vs source-adjudicated vs corrected union).
Run: python -X utf8 -I workflows/local/paper1_final_review_06_proton_table.py"""
import sys, csv
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from paper1_final_review_lib import *

P0 = label_set("P")
SRC = {"CrChR1": "Nagel et al. 2002 abstract: selectively permeable for protons",
       "CaChR1": "verifying source describes a proton-selective channel",
       "CyChR1": "verifying source describes a highly proton-selective channel",
       "CtCCR": "catalogue flag supported by source", "MsCCR": "catalogue flag supported by source",
       "CsCCR": "catalogue flag supported by source"}
rows = []
for k in sorted(P0, key=lambda k: ver[k]["symbol"]):
    r = ver[k]
    orig = r["is_proton"] == "1"; src = r["symbol"] in SRC
    if not (orig or src): continue
    rows.append(dict(id=k, symbol=r["symbol"], lineage=lineage[k], label=r["label"],
                     catalogue_flag_original=int(orig), source_adjudicated=int(src), corrected_flag=int(orig or src),
                     note=SRC.get(r["symbol"], "inferred (bracketed) catalogue annotation kept; source does not address proton selectivity")))
out = R.parent / "selectivity" / "final_review" / "proton_flag_adjudication.tsv" if False else (R / "final_review" / "proton_flag_adjudication.tsv")
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
print(len(rows), "rows;", sum(r["catalogue_flag_original"] for r in rows), "original;", sum(r["corrected_flag"] for r in rows), "corrected ->", out)
