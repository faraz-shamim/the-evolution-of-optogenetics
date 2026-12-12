"""Check dated, accession-independent sources and separate raw reads from proteins."""
import csv
import hashlib
import io
import json
import re
from pathlib import Path
from urllib.parse import urljoin

import requests
import openpyxl
from bs4 import BeautifulSoup
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Kaggle required")
s=requests.Session()
s.mount("https://",HTTPAdapter(max_retries=Retry(total=1,backoff_factor=1,status_forcelist=[429,503])))
log=[]
def get(url,name,params=None):
    try:
        r=s.get(url,params=params,timeout=(5,16))
        r.raise_for_status()
        (out/name).write_bytes(r.content)
        log.append([r.url,name,r.status_code,hashlib.sha256(r.content).hexdigest()])
        return r.content
    except requests.RequestException as e:
        log.append([url,name,str(e),""])
        return b""

p,=src.rglob("registry.tsv")
with p.open() as f:
    reg=list(csv.DictReader(f,delimiter="\t"))
targets={}
for r in reg:
    m=re.match(r"1KP_([A-Z]{4})_",r["sequence_name"])
    if m:
        targets.setdefault(m[1],[]).append(r)
hits=[]
for project in ["PRJEB21674","PRJEB4921"]:
    body=get("https://www.ebi.ac.uk/ena/portal/api/search",project+".tsv",dict(result="read_run",query=f'study_accession="{project}"',
             fields="run_accession,sample_accession,sample_title,experiment_title,scientific_name,first_public",format="tsv",limit=0))
    for rec in csv.DictReader(io.StringIO(body.decode()),delimiter="\t"):
        codes=set(re.findall(r"(?<![A-Z])[A-Z]{4}(?![A-Z])",rec["sample_title"]+" "+rec["experiment_title"]))
        for code in codes & targets.keys():
            for r in targets[code]:
                if rec["scientific_name"].lower().split()[:2]==r["species"].lower().split()[:2]:
                    hits.append([r["id"],code,rec["run_accession"],rec["first_public"],"source reads; assembled sequence unverified"])
with (out/"read_release_links.tsv").open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["id","sample_code","run","first_public","meaning"]);w.writerows(hits)
base="https://ftp.cngb.org/pub/gigadb/pub/10.5524/100001_101000/100627/assemblies/"
listing=get(base,"assembly_listing.html")
get("https://api.datacite.org/dois/10.5524/100627","onekp_release.json")
get("https://dspace.mit.edu/server/api/core/items/056fe767-afb0-4426-bb5d-b27350e71e74","thesis_metadata.json")
get("https://zenodo.org/api/records/15044377","zenodo_record.json")
links=[urljoin(base,a["href"]) for a in BeautifulSoup(listing,"html.parser").select("a[href]")]
(out/"assembly_links.json").write_text(json.dumps(links,indent=2))
for i in range(1,6):
    url=f"https://ars.els-cdn.com/content/image/1-s2.0-S0960982220314263-mmc{i}.xlsx"
    data=get(url,f"2020-supp-{i}.xlsx")
    if data.startswith(b"PK"):
        book=openpyxl.load_workbook(io.BytesIO(data),read_only=True)
        (out/f"supplement-{i}-sheets.json").write_text(json.dumps(book.sheetnames))
with (out/"source_attempts.tsv").open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["url","file","status","sha256"]);w.writerows(log)
(out/"project_counts.json").write_text(json.dumps(dict(target_codes=len(targets),target_records=sum(map(len,targets.values())),
    records_with_source_read_date=len({h[0] for h in hits}),assembly_links=len(links)),indent=2))
