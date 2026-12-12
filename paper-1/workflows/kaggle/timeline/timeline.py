"""Recover dated records with exact domain evidence. Keep bounds and events distinct."""
import csv
import hashlib
import io
import json
import re
import subprocess
import shutil
import time
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from xml.etree import ElementTree as ET

import openpyxl
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Kaggle required")
raw=out/"sources"
raw.mkdir(exist_ok=True)
def path(name):
    p,=src.rglob(name)
    return p
def rows(name):
    with path(name).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(name,items,fields):
    with (out/name).open("w",newline="") as f:
        writer=csv.DictWriter(f,fields,delimiter="\t")
        writer.writeheader()
        writer.writerows(items)
session=requests.Session()
session.mount("https://",HTTPAdapter(max_retries=Retry(total=1,backoff_factor=1,status_forcelist=[429,500,503])))
log=[]
def get(url,filename):
    try:
        r=session.get(url,timeout=(5,12))
        r.raise_for_status()
        (raw/filename).write_bytes(r.content)
        log.append(dict(file=filename,url=url,status=r.status_code,sha256=hashlib.sha256(r.content).hexdigest()))
        return r.content
    except requests.RequestException as exc:
        log.append(dict(file=filename,url=url,status=str(exc),sha256=""))
    finally:
        time.sleep(.35)
reg={r["id"]:r for r in rows("registry.tsv")}
domain={}
for part in path("domains.fasta").read_text().split(">")[1:]:
    k,*seq=part.splitlines()
    domain[k]="".join(seq)
seqdates=defaultdict(list)
assays=defaultdict(list)
leads=[]
def evidence(store,k,date,source,kind):
    store[k].append((date,source,kind))
for k in reg:
    evidence(seqdates,k,"2025-03-18","10.5281/zenodo.15044377","versioned catalogue exact domain")
cross=rows("published_assay_crosswalk.tsv")
for r in cross:
    k=r["species_domain_candidates"]
    if k not in reg:
        continue
    source="10.1128/mbio.01656-21 S1 row "+r["source_row"]
    evidence(seqdates,k,"2021-07-20",source,"published sequence containing domain")
    if r["tested"]=="Y":
        evidence(assays,k,"2021-07-20",source,"tested by this date; aggregate table")
    if r["tested"]=="Y" and "Klapoetke" in r["published_current_reference"]:
        leads.append((k,r["source_protein"],r["source_accession"]))

# Primary screen: require the S1 protein assignment plus an explicit name in a
# primary figure caption concerning photocurrent measurements, not a DOI alone.
article=ET.parse(path("PMC3943671.1__PMC3943671.1.xml"))
captions=[" ".join("".join(fig.itertext()).split()) for fig in article.findall(".//fig/caption")]
for k,symbol,acc in leads:
    if symbol and any("photocurrent" in cap.lower() and re.search(r"(?<!\w)"+re.escape(symbol)+r"(?!\w)",cap) for cap in captions):
        evidence(assays,k,"2014-02-09","10.1038/nmeth.2836 Fig. 1; "+symbol,"primary heterologous assay report")
for ident,date,doi in [("CHR00340","2003-11-13","10.1073/pnas.1936192100"),("CHR00351","2002-06-28","10.1126/science.1072068")]:
    k=next(k for k in reg if reg[k]["source_id"]==ident)
    evidence(assays,k,date,doi,"primary heterologous assay report")

# ENA first-public release of a nucleotide record. Require same named organism,
# sequence version 1, and exact domain in the archived coding translation.
for row in rows("archival_dates.tsv"):
    if row["exact_domain_in_translation"]!="True":
        continue
    k=row["id"]
    species=" ".join(reg[k]["species"].split()[:2]).lower()
    if not row["record_organism"].lower().startswith(species):
        continue
    acc=row["accession_version"]
    body=get("https://www.ebi.ac.uk/ena/browser/api/embl/"+acc,acc+".embl")
    if not body:
        continue
    txt=body.decode()
    dt=re.search(r"^DT\s+(\d{2}-[A-Z]{3}-\d{4}).*Created",txt,re.M|re.I)
    features="".join(line[5:].strip() for line in txt.splitlines() if line.startswith("FT"))
    translated=re.findall(r'/translation="([A-Z*]+)"',features)
    if acc.endswith(".1") and dt and any(domain[k] in t for t in translated):
        evidence(seqdates,k,datetime.strptime(dt[1],"%d-%b-%Y").date().isoformat(),acc,"ENA first release; exact natural CDS")

# Search dated archival catalogue snapshots, including proteins without standalone accessions.
endpoint="https://zenodo.org/api/records/15044377/versions?size=10"
version_data=get(endpoint,"versions.json")
versions=json.loads(version_data)["hits"]["hits"] if version_data else []
if not versions:
    versions=[{"id":11306563,"created":"2024-05-26","metadata":{"publication_date":"2024-05-26"}}]
for version in versions:
    rid=str(version["id"])
    if rid=="15044377":
        continue
    date=max(version["created"][:10],version["metadata"]["publication_date"][:10])
    entries=version.get("files",{}).get("entries",{}) if isinstance(version.get("files"),dict) else {}
    names=[n for n in entries if n.endswith(".xlsx")] or ["Channelrhodopsins_Updated_List.xlsx","Channelrhodopsins_Original_List.xlsx"]
    for name in names:
        body=get(f"https://zenodo.org/records/{rid}/files/{name}?download=1",rid+"-"+name)
        if not body or not body.startswith(b"PK"):
            continue
        book=openpyxl.load_workbook(io.BytesIO(body),read_only=True,data_only=True)
        for sheet in book:
            if sheet.title not in ["channelrhodopsins","full_channelrhodopsins"]:
                continue
            it=iter(sheet.values)
            for head in it:
                if "Sequence" in head and "Species" in head:
                    break
            else:
                continue
            for values in it:
                rec=dict(zip(head,values))
                org=str(rec.get("Species") or "").lower()
                sequence=str(rec.get("Sequence") or "").upper()
                keys=[k for k,d in domain.items() if d in sequence and org.split()[:2]==reg[k]["species"].lower().split()[:2]]
                if len(keys)==1:
                    evidence(seqdates,keys[0],date,f"zenodo:{rid}/{name} row {rec.get('ID')}","historical catalogue exact domain")
        book.close()

# Expand beyond S1 accessions using natural protein coding records and UniProt
# cross-references. The latter can precede the accession used in the assay paper.
protein_ids={r["sequence_name"]:k for k,r in reg.items() if re.fullmatch(r"[A-Z]{3}\d{5,8}\.\d+",r["sequence_name"])}
nucl=defaultdict(set)
for i in range(0,len(protein_ids),30):
    batch=list(protein_ids)[i:i+30]
    body=get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=gb&retmode=xml&id="+",".join(batch),f"proteins{i}.xml")
    if body:
        for rec in ET.fromstring(body).findall("GBSeq"):
            pid=rec.findtext("GBSeq_accession-version")
            k=protein_ids.get(pid)
            if not k or domain[k] not in rec.findtext("GBSeq_sequence","").upper():
                continue
            for q in rec.findall(".//GBQualifier"):
                if q.findtext("GBQualifier_name")=="coded_by":
                    for acc in re.findall(r"([A-Z]+\d+(?:\.\d+)?):",q.findtext("GBQualifier_value","")):
                        nucl[acc].add(k)
for ref in ["Q8RUT8","Q93WP2","Q8L435"]:
    k=next(k for k in reg if reg[k]["symbol"]==("CrChR2" if ref=="Q8RUT8" else "CrChR1"))
    for link in json.loads(path(ref+".json").read_text())["uniProtKBCrossReferences"]:
        if link["database"]=="EMBL":
            nucl[link["id"]].add(k)
for acc,keys in nucl.items():
    url="https://www.ebi.ac.uk/ena/browser/api/embl/"+acc
    # Do not download large chromosome records for a short-domain audit.
    if acc.startswith(("NC_","CM","CP")):
        continue
    body=get(url,"cds-"+acc+".embl")
    if not body:
        continue
    txt=body.decode()
    dt=re.search(r"^DT\s+(\d{2}-[A-Z]{3}-\d{4}).*Created",txt,re.M|re.I)
    org=re.search(r"^OS\s+([^\n]+)",txt,re.M)
    if not dt or not org or not re.search(r"^ID .*; SV 1;",txt,re.M):
        continue
    ft="".join(line[5:].strip() for line in txt.splitlines() if line.startswith("FT"))
    translations=re.findall(r'/translation="([A-Z*]+)"',ft)
    for k in keys:
        if org[1].lower().split()[:2]==reg[k]["species"].lower().split()[:2] and any(domain[k] in t for t in translations):
            evidence(seqdates,k,datetime.strptime(dt[1],"%d-%b-%Y").date().isoformat(),acc.split(".")[0]+".1","ENA first release; exact natural CDS")

# Date a published assay from the original study's public metadata. A later
# table alone, or a construct that matches several native proteins, is insufficient.
for ref,doi in [("CyChR1","10.1111/j.1751-1097.2011.01027.x"),("CaChR1","10.1111/j.1751-1097.2011.01027.x"),
                ("VcChR1","10.1038/nn.2120"),("VcChR2","10.1104/pp.109.143297")]:
    body=get("https://api.crossref.org/works/"+doi,ref+"-publication.json")
    if body:
        msg=json.loads(body)["message"]
        dates=[p["date-parts"][0] for key,p in msg.items() if key in ("published-online","published-print") and len(p["date-parts"][0])==3]
        if dates:
            k=next(k for k in reg if reg[k]["symbol"]==ref)
            evidence(assays,k,"-".join(f"{v:02d}" for v in min(dates)),doi,"primary heterologous assay report")

# The primary 2014 supplement identifies additional tested proteins. Restrict
# matching to single unambiguous symbols occurring in the photocurrent figure.
pdf=get("https://pmc-oa-opendata.s3.amazonaws.com/PMC3943671.1/NIHMS555957-supplement-1.pdf","screen2014.pdf")
if pdf and shutil.which("pdftotext"):
    p=subprocess.run(["pdftotext","-layout",str(raw/"screen2014.pdf"),"-"],capture_output=True)
    for page in p.stdout.decode(errors="replace").split("\f"):
        if not re.search(r"Supplementary Figure 6\b",page,re.I) or "photocurrent" not in page.lower():
            continue
        for k,symbol,acc in leads:
            if symbol and re.search(r"(?<!\w)"+re.escape(symbol)+r"(?!\w)",page):
                evidence(assays,k,"2014-02-09","10.1038/nmeth.2836 Supplementary Fig. 6; "+symbol,"primary heterologous assay report")
events=[]
timeline=[]
for k in reg:
    for category,store in [("sequence",seqdates),("assay",assays)]:
        for date,source,kind in sorted(set(store[k])):
            events.append(dict(id=k,type=category,date=date,source=source,evidence=kind))
    date,source,kind=min(seqdates[k])
    test=min(assays[k],default=("","",""))
    timeline.append(dict(id=k,species=reg[k]["species"],earliest_sequence_located=date,sequence_source=source,
                         earliest_assay_report_located=test[0],assay_source=test[1],assay_evidence=test[2],
                         ordering=("no dated assay located" if not test[0] else "sequence report earlier" if date<test[0] else "same day" if date==test[0] else "assay report earlier")))
save("timeline.tsv",timeline,list(timeline[0]))
save("evidence.tsv",events,list(events[0]))
save("retrieval.tsv",log,["file","url","status","sha256"])
(out/"audit.json").write_text(json.dumps(dict(records=len(reg),sequence_evidence_types=dict(Counter(x["evidence"] for x in events if x["type"]=="sequence")),
    assay_evidence_types=dict(Counter(x["evidence"] for x in events if x["type"]=="assay")),order=dict(Counter(x["ordering"] for x in timeline))),indent=2))
