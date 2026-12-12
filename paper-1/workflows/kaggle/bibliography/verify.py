"""Resolve seed DOIs against PubMed and produce a source-based BibTeX file."""
import csv
import re
from pathlib import Path
from xml.etree import ElementTree as ET
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

src=Path("/kaggle/input")
out=Path("/kaggle/working")
if not src.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle")
registry,=src.rglob("citation_registry.tsv")
with registry.open() as f:
    records=list(csv.DictReader(f,delimiter="\t"))
dois={r["doi"].lower() for r in records}
s=requests.Session()
s.mount("https://",HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
base="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
search=s.get(base+"esearch.fcgi",params=dict(db="pubmed",term=" OR ".join(f'"{d}"[doi]' for d in sorted(dois)),retmode="json",retmax=100),timeout=30)
search.raise_for_status()
(out/"pubmed_search.json").write_bytes(search.content)
ids=search.json()["esearchresult"]["idlist"]
r=s.get(base+"efetch.fcgi",params=dict(db="pubmed",id=",".join(ids),retmode="xml"),timeout=60)
r.raise_for_status()
(out/"pubmed_sources.xml").write_bytes(r.content)
seen={}
def val(node,path):
    part=node.find(path)
    return "" if part is None else " ".join("".join(part.itertext()).split())

for p in ET.fromstring(r.content).findall("PubmedArticle"):
    d=val(p,".//ArticleId[@IdType='doi']").lower()
    if d not in dois:
        continue
    year=val(p,".//JournalIssue/PubDate/Year") or val(p,".//ArticleDate/Year")
    authors=["{}, {}".format(val(a,"LastName"),val(a,"ForeName")) if val(a,"LastName") else val(a,"CollectiveName") for a in p.findall(".//Article/AuthorList/Author")]
    seen[d]=dict(doi=d,pmid=val(p,".//MedlineCitation/PMID"),title=val(p,".//Article/ArticleTitle"),
                 author=" and ".join(authors),journal=val(p,".//Journal/Title"),year=year)
with (out/"verified_refs.bib").open("w") as f:
    for rec in seen.values():
        f.write("@article{pmid"+rec["pmid"]+",\n")
        for key in ["title","author","journal","year","doi"]:
            value=re.sub(r"([&%_#$])",r"\\\1",rec[key])
            f.write(f"  {key} = {{{value}}},\n")
        f.write("}\n\n")
with (out/"pubmed_crosscheck.tsv").open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["doi","pmid","pubmed_title","pubmed_issue_year","status"])
    for d in sorted(dois):
        rec=seen.get(d,{})
        w.writerow([d,rec.get("pmid",""),rec.get("title",""),rec.get("year",""),"DOI matched" if rec else "unresolved"])
