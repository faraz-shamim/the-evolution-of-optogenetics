"""Evaluate dated ascertainment and eligibility; preserve unresolved follow-up."""
import csv
import json
import re
from collections import Counter,defaultdict
from datetime import date
from pathlib import Path
from xml.etree import ElementTree as ET
import openpyxl

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Kaggle required")
def path(name):
    p,=src.rglob(name)
    return p
def read(name):
    with path(name).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(name, rows):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,rows[0],delimiter="\t");w.writeheader();w.writerows(rows)
reg={r["id"]:r for r in read("registry.tsv")}
domains={}
for chunk in path("domains.fasta").read_text().split(">")[1:]:
    k,*seq=chunk.splitlines()
    domains[k]="".join(seq)
events=read("evidence.tsv")
for ev in events:
    if ev["source"]=="10.1104/pp.109.143297":
        ev["evidence"]="author report; spectroscopy directly presented"
def add(k,kind,date_,source,level):
    events.append(dict(id=k,type=kind,date=date_,source=source,evidence=level))
book=openpyxl.load_workbook(path("2020-supp-3.xlsx"),read_only=True,data_only=True)
values=iter(book.active.values)
next(values);header=[str(x or "").strip() for x in next(values)]
for n,row in enumerate(values,3):
    r=dict(zip(header,row))
    seq="".join(str(r.get("Sequence") or "").upper().split())
    species=str(r.get("Species") or "").lower().split()[:2]
    matches=[k for k in reg if reg[k]["species"].lower().split()[:2]==species and domains[k] in seq]
    if len(matches)==1:
        add(matches[0],"sequence","2020-10-15",f"10.1016/j.cub.2020.09.056 mmc3 row {n}","primary supplement exact domain")
book.close()
ref_dates={}
for pm in ET.parse(path("pubmed_sources.xml")).findall("PubmedArticle"):
    doi=pm.findtext(".//ArticleId[@IdType='doi']","").lower()
    d=pm.find(".//ArticleDate[@DateType='Electronic']")
    if d is not None:
        ref_dates[doi]="-".join(d.findtext(k).zfill(2) for k in ["Year","Month","Day"])
ref_dates.update({"10.1126/science.1072068":"2002-06-28","10.1038/nmeth.2836":"2014-02-09","10.1128/mbio.01656-21":"2021-07-20"})
for k,r in reg.items():
    for doi in re.findall(r"doi:([^\s)]+)",r["currents_reference"]):
        d=ref_dates.get(doi.lower())
        if d and doi.lower()!="10.1073/pnas.122243399":
            add(k,"assay",d,doi,"catalogue-attributed publication; assay linkage requires review")
survey=defaultdict(set)
for r in read("published_assay_crosswalk.tsv"):
    k=r["species_domain_candidates"]
    if k in reg:
        survey[k].add(r["tested"])
        if r["tested"]=="Y" and r["published_current_reference"].strip().lower()=="this study":
            add(k,"assay","2021-07-20","10.1128/mbio.01656-21; S1 row "+r["source_row"],"primary heterologous assay report")
    if k in reg and r["tested"]=="Y" and "Klapoetke" in r["published_current_reference"]:
        add(k,"assay","2014-02-09","10.1038/nmeth.2836; 2021 S1 row "+r["source_row"],"published table attribution")
reads=defaultdict(list)
for r in read("read_release_links.tsv"):
    reads[r["id"]].append(r["first_public"])
groups=defaultdict(list)
for ev in events:
    groups[ev["id"]].append(ev)
lines=[]
for k,r in reg.items():
    evs=groups[k]
    origins=sorted((e for e in evs if e["type"]=="sequence"),key=lambda e:e["date"])
    tests=sorted((e for e in evs if e["type"]=="assay"),key=lambda e:e["date"])
    primary=[e for e in tests if e["evidence"]=="primary heterologous assay report"]
    origin=origins[0]
    def delta(day):
        return (date.fromisoformat(day)-date.fromisoformat(origin["date"])).days
    lag=delta(primary[0]["date"]) if primary else None
    attributed=delta(tests[0]["date"]) if tests else None
    lines.append(dict(id=k,species=r["species"],symbol=r["symbol"],earliest_sequence_located=origin["date"],
                      sequence_source=origin["source"],source_read_date=min(reads[k],default=""),
                      earliest_report_or_attribution=tests[0]["date"] if tests else "",report_tier=tests[0]["evidence"] if tests else "",
                      earliest_primary_assay_located=primary[0]["date"] if primary else "",primary_source=primary[0]["source"] if primary else "",
                      days_between_documented_sources=lag,days_including_secondary_attributions=attributed,
                      survey_reported_untested_asof="2021-07-20" if survey[k]=={"N"} else "",
                      survey_negative_after_sequence=survey[k]=={"N"} and origin["date"]<"2021-07-20"))
save("dated_registry.tsv",lines)
save("date_evidence.tsv",events)
summary=dict(records=len(lines),source_2020_supplement=len({e["id"] for e in events if e["evidence"]=="primary supplement exact domain"}),
    with_assay_or_attribution=sum(bool(r["earliest_report_or_attribution"]) for r in lines),
    with_primary=sum(bool(r["earliest_primary_assay_located"]) for r in lines),
    primary_positive_lag=sum((r["days_between_documented_sources"] or 0)>0 for r in lines),
    primary_negative_lag=sum((r["days_between_documented_sources"] or 0)<0 for r in lines),
    primary_zero_lag=sum(r["days_between_documented_sources"]==0 for r in lines),
    primary_positive_species=len({tuple(r["species"].split()[:2]) for r in lines if (r["days_between_documented_sources"] or 0)>0}),
    survey_reported_untested=sum(bool(r["survey_reported_untested_asof"]) for r in lines),
    survey_negative_after_sequence=sum(r["survey_negative_after_sequence"] for r in lines),
    positive_lag_distinct_publications=len({r["primary_source"].split(";")[0] for r in lines if (r["days_between_documented_sources"] or 0)>0}))
(out/"model_decision.json").write_text(json.dumps(summary,indent=2))
