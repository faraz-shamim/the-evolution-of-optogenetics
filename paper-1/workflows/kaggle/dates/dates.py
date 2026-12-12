"""Audit accession-level archival dates and compare their translations with natural domains."""
import csv
import hashlib
import json
import re
import time
from datetime import datetime
from pathlib import Path
from xml.etree import ElementTree as ET
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

def source(name):
    p,=src.rglob(name)
    return p

def save(name,rows,fields):
    with (out/name).open("w",newline="") as stream:
        w=csv.DictWriter(stream,fields,delimiter="\t")
        w.writeheader()
        w.writerows(rows)

with source("published_assay_crosswalk.tsv").open() as f:
    rows=[r for r in csv.DictReader(f,delimiter="\t") if r["species_domain_candidates"] and "|" not in r["species_domain_candidates"]]
domains={}
for section in source("domains.fasta").read_text().split(">")[1:]:
    k,*seq=section.splitlines()
    domains[k]="".join(seq)
acc_pattern=re.compile(r"[A-Z]{1,6}[0-9]{5,10}(?:\.[0-9]+)?")
ids=sorted({r["source_accession"].strip() for r in rows if acc_pattern.fullmatch(r["source_accession"].strip())})
s=requests.Session()
s.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=(429,500,502,503,504))))
archive={}
manifest=[]
for i in range(0,len(ids),25):
    params=dict(db="nuccore",id=",".join(ids[i:i+25]),rettype="gb",retmode="xml")
    response=s.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",params=params,timeout=(10,50))
    response.raise_for_status()
    raw=out/f"nuccore-{i}.xml"
    raw.write_bytes(response.content)
    manifest.append(dict(file=raw.name,url=response.url,sha256=hashlib.sha256(response.content).hexdigest(),retrieved_utc=response.headers.get("date","")))
    for rec in ET.fromstring(response.content).findall("GBSeq"):
        acc=rec.findtext("GBSeq_primary-accession")
        translations=[q.findtext("GBQualifier_value","").replace(" ","") for q in rec.findall(".//GBQualifier")
                      if q.findtext("GBQualifier_name")=="translation"]
        archive[acc]=dict(version=rec.findtext("GBSeq_accession-version"),created=rec.findtext("GBSeq_create-date"),
                          organism=rec.findtext("GBSeq_organism"),translations=translations)
    time.sleep(.4)
output=[]
for r in rows:
    acc=r["source_accession"].strip()
    record=archive.get(acc.split(".")[0],{})
    k=r["species_domain_candidates"]
    verified=any(domains[k] in tr for tr in record.get("translations",[]))
    creation=record.get("created","")
    output.append(dict(id=k,source_row=r["source_row"],requested_accession=acc,accession_version=record.get("version",""),
                       archival_creation_date=datetime.strptime(creation,"%d-%b-%Y").date().isoformat() if creation else "",
                       record_organism=record.get("organism",""),exact_domain_in_translation=verified,
                       published_test_status=r["tested"],reported_currents_reference=r["published_current_reference"]))
save("archival_dates.tsv",output,list(output[0]))
if manifest:
    save("date_source_manifest.tsv",manifest,list(manifest[0]))
(out/"date_feasibility.json").write_text(json.dumps(dict(linked_source_rows=len(rows),
    distinct_parseable_accessions=len(ids),accessions_returned=len(archive),
    rows_with_date_and_exact_translation=sum(bool(r["archival_creation_date"]) and r["exact_domain_in_translation"] for r in output)),indent=2))
