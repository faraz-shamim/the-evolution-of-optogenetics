"""Count historically dated PubMed articles under explicit organism name definitions."""
import csv
import hashlib
import json
from pathlib import Path
import time

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

out = Path("/kaggle/working")
if not out.is_dir() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run on Kaggle.")
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1,
              status_forcelist=(429,500,502,503,504))))
organisms={"Chlamydomonas reinhardtii":["Chlamydomonas reinhardtii","Chlamydomonas reinhardi","Chlamydomonas reinhardii"],
           "Volvox carteri":["Volvox carteri"]}
rows=[]
for organism, names in organisms.items():
    definitions=[("canonical",names[:1])]
    if len(names)>1:
        definitions.append(("spelling_sensitivity",names))
    for definition, labels in definitions:
        for start,end in [(1800,1969),(1970,1979),(1980,1989),(1990,1999),(2000,2001)]:
            terms=" OR ".join(f'"{v}"[Title/Abstract]' for v in labels)
            query=f'({terms}) AND ("{start}/01/01"[Date - Publication] : "{end}/12/31"[Date - Publication])'
            response=session.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
               params={"db":"pubmed","term":query,"retmode":"json","retmax":9999,"tool":"OptoEvolution"},timeout=(10,35))
            response.raise_for_status()
            payload=response.json()["esearchresult"]
            count=int(payload["count"])
            if len(set(payload["idlist"]))!=count:
                raise ValueError("Incomplete PMID list")
            key=f"{organism.split()[0]}-{definition}-{start}.json"
            (out/key).write_bytes(response.content)
            rows.append(dict(organism=organism,definition=definition,start=start,end=end,records=count,
                             query=query,raw_file=key,sha256=hashlib.sha256(response.content).hexdigest(),
                             translation=payload["querytranslation"],warnings=json.dumps(payload.get("warninglist",{}))))
            time.sleep(0.5)
with (out/"historical_counts.tsv").open("w",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
