"""Pre-specified focal ranks and a supported, unrooted protein gene tree."""
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from time import monotonic

inp = Path("/kaggle/input")
out = Path("/kaggle/working")
if not out.is_dir() or not inp.is_dir():
    raise SystemExit("Run on Kaggle.")

def source(name):
    p, = inp.rglob(name)
    return p

with source("registry.tsv").open() as stream:
    records = {r["source_id"]:r for r in csv.DictReader(stream,delimiter="\t")}
focals = {"CHR00340","CHR00351"}
species = {k:tuple(r["species"].split()[:2]) for k,r in records.items()}
rows = []
for method in ["linsi","auto"]:
    path = source(method+".faa")
    data = {}
    for section in path.read_text().split(">")[1:]:
        key,*seq = section.splitlines()
        data[key]="".join(seq)
    if data.keys() != records.keys():
        raise ValueError("Alignment and registry keys differ")
    lengths = {k:len(v.replace("-","")) for k,v in data.items()}
    for f in sorted(focals):
        family = sorted(k for k in data if records[k]["family"]==records[f]["family"])
        representatives = {}
        for k in family:
            representatives.setdefault(species[k],k)
        representatives[species[f]]=f
        for rule, cohort in [("all",family),("one_per_species",list(representatives.values()))]:
            nearest = {cut:{} for cut in (0.7,0.9)}
            for i, k in enumerate(cohort):
                for j in cohort[:i]:
                    if species[k]==species[j]:
                        continue
                    pairs=[(a,b) for a,b in zip(data[k],data[j]) if "-" not in (a,b)]
                    if not pairs:
                        continue
                    fraction=len(pairs)/min(lengths[k],lengths[j])
                    dist=sum(a!=b for a,b in pairs)/len(pairs)
                    for cut, table in nearest.items():
                        if fraction >= cut:
                            for key in (k,j):
                                table[key]=min(table.get(key,1.),dist)
            for cut, table in nearest.items():
                if f not in table:
                    raise ValueError("Focal rank cannot be estimated")
                d=table[f]
                ties=sum(x==d for x in table.values())
                rows.append(dict(id=f,method=method,sampling=rule,min_overlap=cut,group=records[f]["family"],
                                 n=len(table),ties=ties,nearest_distance=d,
                                 percentile=100*(sum(x<d for x in table.values())+0.5*ties)/len(table)))
with (out/"focal_ranks.tsv").open("w",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
if not (shutil.which("iqtree2") or shutil.which("iqtree")):
    subprocess.run(["apt-get","-o","Acquire::Retries=2","update","-qq"],check=True)
    subprocess.run(["apt-get","install","--no-install-recommends","-y","iqtree"],check=True)
exe=shutil.which("iqtree2") or shutil.which("iqtree")
alignment=source("linsi.faa")
cmd=[exe,"-s",str(alignment),"-m","MFP","-mset","LG,WAG,JTT","-B","1000","--alrt","1000",
     "-nt","2","-seed","20261203","--prefix",str(out/"chlorophyta")]
start=monotonic()
subprocess.run(cmd,check=True)
if not (out/"chlorophyta.treefile").stat().st_size:
    raise ValueError("Missing gene tree")
(out/"tree_run.json").write_text(json.dumps(dict(command=cmd,wall_seconds=monotonic()-start,
    input_sha256=hashlib.sha256(alignment.read_bytes()).hexdigest()),indent=2))
