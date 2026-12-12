"""Validation of the pool_enumeration.py aligner (not a protocol run; run after the amendment run, results not used in the decision).

Aligns the focal domains with the same code to (1) two later-published Volvox channelrhodopsin records that are true
distant channelrhodopsins (EU285659.1, EU285660.1; positives, expected to pass the thresholds) and (2) two archaeal sensory
rhodopsin records whose BLAST values were obtained in run 1 (U62676.1, X51682.1; expected to give similar identity and
coverage). Usage: python -I pool_enumeration_validation.py <repo_root>
"""
import gzip, hashlib, json, math, re, sys
from pathlib import Path
import numpy as np, parasail, requests

ROOT = Path(sys.argv[1]).resolve()
src = (ROOT / "workflows" / "local" / "pool_enumeration.py").read_text()
head = src.split("# ---------------------------------------------------------------- queries")[0]
align = src.split("# ---------------------------------------------------------------- 6. alignment")[1].split("rows = []")[0]
ns = {}
exec(head.replace("ROOT = Path(sys.argv[1]).resolve()", f"ROOT = Path(r'{ROOT}')").replace("RAW.mkdir(parents=True, exist_ok=True)", "pass"), ns)
queries = {}
for block in (ROOT / "results" / "pool_search" / "queries.fasta").read_text().split(">")[1:]:
    name, *seq = block.splitlines()
    queries[name.strip()] = "".join(seq).strip()
ns.update(queries=queries, profiles={k: parasail.profile_create_16(v, parasail.blosum62) for k, v in queries.items()},
          MINRAW={k: math.ceil(math.log(ns["KK"] * len(v) * ns["NDB"] / ns["EXPECT"]) / ns["LAMBDA"]) for k, v in queries.items()},
          np=np, parasail=parasail, math=math)
exec(align, ns)
for acc in ("EU285659.1", "EU285660.1", "U62676.1", "X51682.1"):
    text = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                        params=dict(db="nuccore", id=acc, rettype="fasta", retmode="text", tool="seq-date-audit"), timeout=60).text
    seq = "".join(text.splitlines()[1:])
    res = ns["align_record"](ns["six_frames"](seq))
    for q, r in res.items():
        print(acc, q, "len", len(seq), "score", r["best_score"], "counted", r["counted_hsps"],
              "identity %.3f coverage %.3f" % (r["identity"], r["coverage"]), "best identity %.3f best coverage %.3f" % (r["best_identity"], r["best_coverage"]),
              "E %.2g" % r["best_evalue"])
