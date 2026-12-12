"""Align source-labelled domains, validate round trips and map CrChR2 positions."""
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

inputs = Path("/kaggle/input")
out = Path("/kaggle/working")
if not inputs.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")
source, = inputs.rglob("domains.fasta")
ref_map, = inputs.rglob("focal_reference_matches.tsv")

def fasta(text):
    seqs = {}
    for part in text.split(">")[1:]:
        title, *seq = part.splitlines()
        key = title.split(":")[-1]
        if key in seqs:
            raise ValueError(f"Duplicate record {key}")
        seqs[key] = "".join(seq).upper()
    return seqs

if not shutil.which("mafft"):
    subprocess.run(["apt-get","-o","Acquire::Retries=2","update","-qq"],check=True)
    subprocess.run(["apt-get","install","--no-install-recommends","-y","mafft"],check=True)
seqs = fasta(source.read_text())
short = out / "input_domains.faa"
short.write_text("".join(f">{k}\n{v}\n" for k,v in seqs.items()))
with ref_map.open() as f:
    focal, = [r for r in csv.DictReader(f, delimiter="\t") if r["accession"] == "Q8RUT8"]
focal_id = focal["id"].split(":")[-1]
runtime = {"input_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
           "mafft":subprocess.run(["mafft","--version"],capture_output=True,text=True,check=True).stderr.strip(),
           "alignments":[]}
for label, opts in [("linsi",["--localpair","--maxiterate","1000"]),("auto",["--auto"])]:
    path = out / f"{label}.faa"
    cmd = ["mafft","--thread","2","--amino",*opts,str(short)]
    with path.open("w") as f, (out / f"{label}.log").open("w") as log:
        subprocess.run(cmd,stdout=f,stderr=log,check=True)
    aln = fasta(path.read_text())
    if seqs != {k:v.replace("-","") for k,v in aln.items()} or len({len(v) for v in aln.values()}) != 1:
        raise ValueError("Alignment round trip failed")
    position = int(focal["domain_start_1based"]) - 1
    with (out / f"{label}_Q8RUT8_map.tsv").open("w",newline="") as f:
        writer = csv.writer(f,delimiter="\t")
        writer.writerow(["alignment_column_1based","reference_position_1based","amino_acid"])
        for col, residue in enumerate(aln[focal_id], 1):
            if residue != "-":
                position += 1
                writer.writerow([col,position,residue])
    if position != int(focal["domain_end_inclusive"]):
        raise ValueError("Reference end mismatch")
    runtime["alignments"].append(dict(method=label,command=cmd,sequences=len(aln),
                                      columns=len(aln[focal_id]),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
(out/"alignment_qc.json").write_text(json.dumps(runtime,indent=2))
