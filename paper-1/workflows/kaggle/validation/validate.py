"""Compare unrooted tree splits among one-to-one, exact shared domains."""
import csv
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

inp = Path("/kaggle/input")
out = Path("/kaggle/working")
if not inp.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle")
subprocess.run([sys.executable,"-m","pip","install","--quiet","biopython==1.86"],check=True)
from Bio import Phylo

def source(pattern):
    path, = inp.rglob(pattern)
    return path

seqs = defaultdict(str)
msf = source("*sd003.txt").read_text().split("//",1)[1]
for line in msf.splitlines():
    fields=line.split()
    if len(fields)>1 and not fields[0].isdigit():
        seqs[fields[0]] += re.sub("[^A-Z]","","".join(fields[1:]).upper())
matches={}
for part in source("domains.fasta").read_text().split(">")[1:]:
    key,*lines=part.splitlines()
    domain="".join(lines)
    matches[key.split(":")[-1]]=[k for k,v in seqs.items() if domain in v]
freq=Counter(k for candidates in matches.values() for k in candidates)
with (out/"domain_crosswalk.tsv").open("w",newline="") as f:
    writer=csv.writer(f,delimiter="\t")
    writer.writerow(["source_id","published_sequence_names","unique_in_both"])
    for k,v in matches.items():
        writer.writerow([k,"|".join(v),len(v)==1 and freq[v[0]]==1])
published=Phylo.read(source("*sd002.txt"),"newick")
computed=Phylo.read(source("chlorophyta.treefile"),"newick")
new_names={t.name for t in computed.get_terminals()}
old_names={t.name for t in published.get_terminals()}
lookup={v[0]:k for k,v in matches.items() if len(v)==1 and freq[v[0]]==1 and k in new_names and v[0] in old_names}
universe=set(lookup.values())
if len(universe)<4:
    raise ValueError("Insufficient uniquely matched tips")

def splits(tree, translation):
    found=set()
    for node in tree.find_clades():
        side={translation[t.name] for t in node.get_terminals() if t.name in translation}
        opposite=universe-side
        if min(len(side),len(opposite))>1:
            found.add(min([tuple(sorted(side)),tuple(sorted(opposite))],key=lambda s:(len(s),s)))
    return found

old=splits(published,lookup)
new=splits(computed,{k:k for k in universe})
summary=dict(shared_tips=len(universe),published_splits=len(old),new_splits=len(new),
             shared_splits=len(old & new),published_only=len(old-new),new_only=len(new-old),
             fraction_of_published_splits_recovered=len(old & new)/len(old))
(out/"split_validation.json").write_text(json.dumps(summary,indent=2))
