"""Reconcile separate test and function annotations with independently curated references."""
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
import matplotlib.pyplot as plt

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

def source(name):
    path,=src.rglob(name)
    return path

def read(name):
    with source(name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def fasta(name):
    result={}
    for record in source(name).read_text().split(">")[1:]:
        k,*seq=record.splitlines()
        result[k]="".join(seq)
    return result

def save(name,rows,fields):
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fields,delimiter="\t")
        w.writeheader()
        w.writerows(rows)

def flag(s):
    return (s or "").strip().upper()

registry={r["id"]:r for r in read("registry.tsv")}
domains=fasta("domains.fasta")
full=fasta("channelrhodopsins.fasta")
matches=defaultdict(list)
audit=[]
for idx,r in enumerate(read("mbio.01656-21-sd001.xlsx-sheet0.tsv"),2):
    seq="".join((r["Sequence"] or "").split()).upper()
    if not seq:
        continue
    pool=[k for k,d in domains.items() if d in seq]
    org=(r["Source organism"] or "").strip().casefold()
    keys=[]
    for k in pool:
        binomial=" ".join(registry[k]["species"].casefold().split()[:2])
        if re.match(re.escape(binomial)+r"(?:$|[\s,;(/-])",org):
            keys.append(k)
    evidence=dict(source_row=idx,source_protein=r["Protein Name"],source_species=r["Source organism"],
                  source_accession=r["Genbank Accession Number"],tested=flag(r["Tested?"]),
                  functional=flag(r["Functional?"]),selectivity=flag(r["Selectivity confirmed?"]),
                  published_current_reference=r["Reference Currents"])
    audit.append(dict(evidence,domain_candidates="|".join(pool),species_domain_candidates="|".join(keys)))
    if len(keys)==1:
        k=keys[0]
        matches[k].append(dict(evidence,whole_match=seq==full[k]))
save("published_assay_crosswalk.tsv",audit,list(audit[0]))
coverage=Counter()
records=[]
for k,r in registry.items():
    matched=matches[k]
    statuses={(m["tested"],m["functional"]) for m in matched}
    if not statuses:
        status="no unique link"
    elif len(statuses)>1:
        status="conflicting source rows"
    else:
        t,f=statuses.pop()
        status={("Y","Y"):"tested, current detected",("Y","N"):"tested, current undetected"}.get(
            (t,f),"other published status")
    ref=int(bool(r["currents_reference"].strip()))
    records.append(dict(id=k,source_rows="|".join(str(m["source_row"]) for m in matched),status=status,
                        any_whole_protein_match=any(m["whole_match"] for m in matched),catalogue_reference_present=ref))
    coverage[status,ref]+=1
save("assay_record_evidence.tsv",records,list(records[0]))
values=[]
for status in sorted({s for s,_ in coverage}):
    n=coverage[status,0]+coverage[status,1]
    values.append(dict(status=status,records=n,reference_present=coverage[status,1],reference_blank=coverage[status,0],
                       fraction_with_reference=coverage[status,1]/n))
if sum(r["records"] for r in values)!=len(registry):
    raise ValueError("Denominator mismatch")
save("assay_summary.tsv",values,list(values[0]))
plot=[r for r in values if r["status"].startswith("tested,")]
if plot:
    fig,ax=plt.subplots(figsize=(7,2.7),layout="constrained")
    labels=[r["status"].replace("tested, ","").capitalize() for r in plot]
    present=[r["reference_present"] for r in plot]
    ax.barh(labels,present,color="#216782",label="Reference present")
    ax.barh(labels,[r["reference_blank"] for r in plot],left=present,color="#D7B070",label="Reference blank")
    ax.set_xlabel("Linked Chlorophyta catalogue records")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,1.35),ncols=2,frameon=False)
    fig.savefig(out/"linked_assay_coverage.pdf",bbox_inches="tight")
