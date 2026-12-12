"""Retrieve the literature search, bibliographic evidence and 2021 supplements."""
import csv
import hashlib
import io
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from openpyxl import load_workbook

root = Path("/kaggle/working")
if not root.exists() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run on Kaggle.")
raw = root / "raw"
raw.mkdir(exist_ok=True)
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(total=2, backoff_factor=1,
              status_forcelist=(429, 500, 502, 503, 504))))
api = "https://www.ebi.ac.uk/europepmc/webservices/rest"
manifest = []
failures = []

def fetch(url, filename, params=None):
    try:
        response = session.get(url, params=params, timeout=(10, 45))
        response.raise_for_status()
        path = raw / filename
        path.write_bytes(response.content)
        manifest.append(dict(file=filename, url=response.url, bytes=len(response.content),
                             sha256=hashlib.sha256(response.content).hexdigest(),
                             acquired=datetime.now(timezone.utc).isoformat()))
        return response.content
    except requests.RequestException as exc:
        failures.append(dict(file=filename, error=str(exc), url=url))
    finally:
        time.sleep(0.4)

def tsv(path, rows, keys):
    with (root / path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, keys, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

queries = {
    "coverage": 'TITLE_ABS:(channelrhodopsin* AND (sampling OR bias OR coverage OR bibliometric* OR "research attention"))',
    "comparative": 'TITLE_ABS:(channelrhodopsin* AND (phylogen* OR taxonom* OR "natural diversity"))',
    "historical": 'TITLE_ABS:(Chlamydomonas AND (phototaxis OR photoreceptor OR "expressed sequence tags")) AND FIRST_PDATE:[1900-01-01 TO 2001-12-31]',
    "seeds": " OR ".join([f"PMCID:{v}" for v in ["PMC8406140","PMC8818676","PMC3253254","PMC3943671"]] +
                         [f"(EXT_ID:{v} AND SRC:MED)" for v in ["12089443","14615590","12060707","16116447"]]),
}
hits = []
query_log = []
for tag, query in queries.items():
    cursor = "*"
    while cursor:
        page = hashlib.sha256(cursor.encode()).hexdigest()[:12]
        bounded = f"({query}) AND FIRST_PDATE:[1800-01-01 TO 2026-12-03]"
        payload = fetch(api + "/search", f"{tag}-{page}.json", dict(query=bounded,
                        format="json", pageSize=100, cursorMark=cursor))
        if not payload:
            break
        result = json.loads(payload)
        records = result["resultList"]["result"]
        hits.extend(dict(r, search=tag) for r in records)
        query_log.append(dict(search=tag, query=bounded, total=result["hitCount"], returned=len(records)))
        next_cursor = result.get("nextCursorMark")
        cursor = next_cursor if records and next_cursor != cursor else None
tsv("search_log.tsv", query_log, ["search","query","total","returned"])
tsv("search_hits.tsv", hits, ["search","source","id","pmcid","doi","title","authorString","journalTitle","pubYear","firstPublicationDate"])

inventory = []
bucket = "https://pmc-oa-opendata.s3.amazonaws.com"
for pmcid in ["PMC8406140","PMC8818676","PMC3253254","PMC3943671"]:
    listed = fetch(bucket, f"{pmcid}-listing.xml", {"list-type":2, "prefix":pmcid+"."})
    if not listed:
        continue
    keys = ElementTree.fromstring(listed).findall(".//{*}Key")
    for item in keys:
        key = item.text
        short = Path(key).name
        is_article = short.startswith(pmcid) and short.endswith((".xml",".json"))
        is_supp = pmcid == "PMC8406140" and not short.startswith(pmcid) and short.lower().endswith((".xlsx",".txt",".aln",".nwk",".fasta"))
        if not (is_article or is_supp):
            continue
        body = fetch(bucket+"/"+key, key.replace("/","__"))
        if not body or not is_supp:
            continue
        inventory.append(dict(file=short, bytes=len(body), sha256=hashlib.sha256(body).hexdigest()))
        if short.endswith(".xlsx"):
            book = load_workbook(io.BytesIO(body), data_only=True, read_only=True)
            for i, sheet in enumerate(book):
                with (root / f"{short}-sheet{i}.tsv").open("w", encoding="utf-8", newline="") as stream:
                    csv.writer(stream, delimiter="\t").writerows(sheet.values)
            book.close()
tsv("supplements.tsv", inventory, ["file","bytes","sha256"])
tsv("manifest.tsv", manifest, ["file","url","bytes","sha256","acquired"])
(root / "retrieval_failures.json").write_text(json.dumps(failures, indent=2))
if not query_log or not hits or not inventory:
    raise ValueError("Search or supplementary retrieval incomplete; inspect manifest and listings")
