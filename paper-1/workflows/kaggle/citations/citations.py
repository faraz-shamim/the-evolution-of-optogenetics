"""Cross-check seed records and log supplementary searches using public APIs."""
import csv
import hashlib
import json
import re
import time
from pathlib import Path
from datetime import datetime, timezone
from requests import Session, RequestException

root=Path("/kaggle/working")
if not root.is_dir() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run on Kaggle.")
raw=root/"raw"
raw.mkdir(exist_ok=True)
s=Session()
manifest=[]
errors=[]
def get(label,url,params=None):
    for attempt in range(3):
        try:
            r=s.get(url,params=params,timeout=(8,25))
            if r.status_code in (429,500,502,503,504) and attempt<2:
                time.sleep(min(10,2**(attempt+1)))
                continue
            r.raise_for_status()
            body=r.json()
            (raw/(label+".json")).write_bytes(r.content)
            manifest.append(dict(file=label+".json",url=r.url,utc=datetime.now(timezone.utc).isoformat(),
                                 sha256=hashlib.sha256(r.content).hexdigest()))
            return body
        except (ValueError, RequestException) as exc:
            errors.append(dict(label=label,error=str(exc)))
            return None
        finally:
            time.sleep(.4)

def save(name,rows,fields):
    with (root/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fields,delimiter="\t")
        w.writeheader()
        w.writerows(rows)

dois=["10.1038/351489a0","10.1016/S0006-3495(99)77326-1","10.1093/dnares/6.6.369",
      "10.1146/annurev.arplant.52.1.363","10.1073/pnas.122243399","10.1126/science.1072068",
      "10.1073/pnas.1936192100","10.1038/nn1525","10.1111/j.1751-1097.2011.01027.x",
      "10.1038/nmeth.2836","10.1128/mbio.01656-21","10.3389/fncel.2021.800313",
      "10.1016/j.cub.2020.09.056","10.1126/sciadv.add7729"]
rows=[]
for i,doi in enumerate(dois):
    c=get(f"crossref-{i}","https://api.crossref.org/works/"+doi)
    e=get(f"europepmc-{i}","https://www.ebi.ac.uk/europepmc/webservices/rest/search",
          dict(query=f'DOI:"{doi}" AND SRC:MED',format="json"))
    if not c:
        continue
    record=c["message"]
    found=[r for r in (e or {}).get("resultList",{}).get("result",[]) if r.get("doi","").lower()==doi.lower()]
    title=record["title"][0]
    norm=lambda t: re.sub(r"[^a-z0-9]","",re.sub("<[^>]+>","",t.lower()))
    ep=found[0] if len(found)==1 else {}
    rows.append(dict(doi=record["DOI"],title=title,authors=" | ".join(
                    " ".join([a.get("given",""),a.get("family","")]).strip() for a in record.get("author",[])),
                    journal="; ".join(record.get("container-title",[])),year=record["published"]["date-parts"][0][0],
                    pmid=ep.get("id",""),pmcid=ep.get("pmcid",""),europepmc_title=ep.get("title",""),
                    title_agreement=bool(ep) and norm(title)==norm(ep["title"])))
save("citation_registry.tsv",rows,["doi","title","authors","journal","year","pmid","pmcid","europepmc_title","title_agreement"])
q="channelrhodopsin phylogenetic sampling experimental characterization research attention"
get("crossref-search","https://api.crossref.org/works",{"query.bibliographic":q,"rows":50})
get("openalex-search","https://api.openalex.org/works",{"search":q,"per_page":50})
get("semantic-scholar-search","https://api.semanticscholar.org/graph/v1/paper/search",
    {"query":q,"limit":50,"fields":"title,abstract,year,externalIds"})
save("literature_manifest.tsv",manifest,["file","url","utc","sha256"])
(root/"provider_errors.json").write_text(json.dumps(errors,indent=2))
if not rows:
    raise RuntimeError("No citation metadata retrieved")
