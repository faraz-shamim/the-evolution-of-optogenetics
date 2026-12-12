"""Exploratory species-level association with archived PubMed searches."""
import csv
import json
import time
from collections import defaultdict
from pathlib import Path
import requests
from scipy.stats import spearmanr
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")
def read(name):
    p,=src.rglob(name)
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
registry={r["id"]:r for r in read("registry.tsv")}
flags=defaultdict(set)
for r in read("published_assay_crosswalk.tsv"):
    key=r["species_domain_candidates"]
    if key in registry and r["tested"] in ("Y","N"):
        flags[key].add(r["tested"])
species=defaultdict(list)
for k,v in flags.items():
    if len(v)==1:
        species[" ".join(registry[k]["species"].split()[:2])].append(v=={"Y"})
s=requests.Session()
s.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=(429,500,502,503,504))))
rows=[]
for i,(name,values) in enumerate(sorted(species.items())):
    query=f'"{name}"[Title/Abstract] AND ("1800/01/01"[Date - Publication] : "2001/12/31"[Date - Publication])'
    row=dict(species=name,eligible=len(values),tested=sum(values),fraction=sum(values)/len(values),query=query,count=None,status="unresolved")
    try:
        r=s.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params=dict(db="pubmed",term=query,retmode="json",retmax=0),timeout=(8,20))
        r.raise_for_status()
        data=r.json()["esearchresult"]
        (out/f"pubmed-{i}.json").write_bytes(r.content)
        translation=data.get("querytranslation","").casefold()
        if f'"{name.casefold()}"[title/abstract]' in translation:
            row.update(count=int(data["count"]),status="literal phrase verified")
        elif int(data["count"])==0 and not data.get("errorlist",{}).get("fieldsnotfound"):
            row.update(status="unverified phrase with no hits")
    except (requests.RequestException,ValueError,KeyError) as exc:
        row["status"]=str(exc)
    rows.append(row)
    time.sleep(.45)
with (out/"species_coverage.tsv").open("w",newline="") as f:
    w=csv.DictWriter(f,rows[0],delimiter="\t")
    w.writeheader()
    w.writerows(rows)
valid=[r for r in rows if r["count"] is not None]
def rho(group):
    if len({r["count"] for r in group})<2 or len({r["fraction"] for r in group})<2:
        return None
    return float(spearmanr([r["count"] for r in group],[r["fraction"] for r in group]).statistic)
leave=[v for r in valid if (v:=rho([x for x in valid if x!=r])) is not None]
result=dict(species_considered=len(rows),species_valid=len(valid),rho=rho(valid),
            without_chlamydomonas=rho([r for r in valid if r["species"]!="Chlamydomonas reinhardtii"]),
            leave_one_range=[min(leave),max(leave)] if leave else None)
(out/"attention_result.json").write_text(json.dumps(result,indent=2))
