"""Selectivity paper, step 1: candidate label table and retrieval of every cited source.

Protocol: protocol/selectivity_transfer.md (frozen 2026-12-15). Runs on Kaggle only.
Outputs: candidate_labels.tsv, source_retrieval.tsv, snippets.tsv, fulltext/*.txt.gz, runtime.json
"""
import csv, gzip, hashlib, json, platform, re, signal, sys, time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import openpyxl, requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path("/kaggle/working")
if not ROOT.is_dir() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run this experiment on Kaggle.")
(ROOT / "fulltext").mkdir(exist_ok=True)
S = requests.Session()
S.mount("https://", HTTPAdapter(max_retries=Retry(total=3, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504))))
S.headers["User-Agent"] = "channelrhodopsin-label-audit/1.0"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"

NAME = "Channelrhodopsins_Updated_List.xlsx"
MD5 = "d94c48036b49f186ef06f56f11033672"
body = S.get(f"https://zenodo.org/records/15044377/files/{NAME}?download=1", timeout=(15, 120)).content
assert hashlib.md5(body).hexdigest() == MD5, "publisher checksum mismatch"
(ROOT / NAME).write_bytes(body)
sha = hashlib.sha256(body).hexdigest()

wb = openpyxl.load_workbook(ROOT / NAME, read_only=True, data_only=True)
rows = list(wb["full_channelrhodopsins"].values)
head = [str(x).strip() if x else "" for x in rows[0]]
ix = {n: i for i, n in enumerate(head) if n}
data = [r for r in rows[1:] if r[ix["ID"]]]
assert len(data) == 639, len(data)
cur = lambda r: (r[ix["Currents"]] or "")
counts = {k: sum(cur(r) == k for r in data) for k in ("anion channel", "cation channel", "potassium channel")}
assert counts == {"anion channel": 64, "cation channel": 43, "potassium channel": 6}, counts

def dois(text):
    return re.findall(r"\[([^\]]+)\]\(doi:([^)]+)\)", text or "")

def aliases(r):
    out = set()
    sym = re.sub(r"\[[^\]]*\]", "", str(r[ix["Symbol"]] or ""))
    for a in re.split(r"[,;]", sym):
        a = a.strip()
        if len(a) >= 3: out.add(a)
    for a in re.findall(r"\b[A-Z]{1,3}\d{5,8}(?:\.\d)?\b", str(r[ix["Constructs"]] or "")):
        out.add(a)
    return sorted(out)

cands = []
for r in data:
    if cur(r) not in counts: continue
    refs = dois(str(r[ix["Currents reference"]]))
    cands.append(dict(
        id=r[ix["ID"]], symbol=str(r[ix["Symbol"]] or ""), species=str(r[ix["Species"]] or ""),
        taxonomic_group=str(r[ix["Taxonomic group"]] or ""), currents=cur(r),
        cation_selectivity=str(r[ix["Cation selectivity"]] or ""),
        ref_raw=str(r[ix["Currents reference"]] or ""), first_mention=str(r[ix["First mention"]] or ""), refs=";".join(d for _, d in refs), ref_names=";".join(n for n, _ in refs),
        constructs=str(r[ix["Constructs"]] or ""), aliases="|".join(aliases(r)),
        other_comments=str(r[ix["Other comments"]] or ""),
        domain_sha256=hashlib.sha256(str(r[ix["Rhodopsin domain sequence"]]).upper().encode()).hexdigest()))
def tsv(name, rows):
    with (ROOT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
tsv("candidate_labels.tsv", cands)

import os, threading, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, TimeoutError as FTimeout

def strip(xml):
    """Paragraphs, captions and table rows from JATS XML, excluding the reference list."""
    try:
        root = ET.fromstring(xml.encode("utf-8") if isinstance(xml, str) else xml)
    except ET.ParseError:
        t = re.sub(r"<[^>]+>", " ", xml); return [re.sub(r"\s+", " ", t).strip()] if t.strip() else []
    out = []
    def local(e): return e.tag.split("}")[-1] if isinstance(e.tag, str) else ""
    def walk(e):
        n = local(e)
        if n in ("ref-list", "ref", "back-ref"): return
        if n in ("p", "caption"):
            t = re.sub(r"\s+", " ", "".join(e.itertext())).strip()
            if t: out.append(t)
            if n == "p": return
        if n == "tr":
            t = " | ".join(re.sub(r"\s+", " ", "".join(c.itertext())).strip() for c in e if local(c) in ("td", "th"))
            if t.strip(" |"): out.append("[row] " + t)
            return
        for c in e: walk(c)
    walk(root)
    return out

def get(url, **kw):
    return S.get(url, timeout=(15, 120), **kw)

def fetch_source(doi):
    t0 = time.time()
    log = dict(doi=doi, route="", pmcid="", status="not_retrieved", chars=0, note="", seconds=0)
    pmcid = ""; abstract = ""; ppr = ""
    try:  # NCBI id converter, fast
        j = get("https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/", params=dict(ids=doi, format="json", tool="chr-audit", idtype="doi")).json()
        pmcid = (j.get("records") or [{}])[0].get("pmcid", "") or ""
    except Exception as e:
        log["note"] += f"idconv:{type(e).__name__} "
    cands = []
    if pmcid:
        cands.append(("ncbi_pmc", lambda: get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi", params=dict(db="pmc", id=pmcid, retmode="xml", tool="chr-audit"))))
        cands.append(("europepmc_pmc", lambda: get(f"{EPMC}/{pmcid}/fullTextXML")))
    best = (0, "", [])
    for route, fn in cands:
        try:
            x = fn()
            if x.status_code == 200 and len(x.text) > 5000:
                paras = strip(x.text); chars = sum(map(len, paras))
                if chars > best[0]: best = (chars, route, paras)
                if chars >= 8000: break
            else:
                log["note"] += f"{route}:{x.status_code} "
        except Exception as e:
            log["note"] += f"{route}:{type(e).__name__} "
    if best[0] < 8000:
        try:  # Europe PMC search: preprint id and abstract
            q = get(f"{EPMC}/search", params=dict(query=f'DOI:"{doi}"', format="json", resultType="core")).json()
            res = q.get("resultList", {}).get("result", [])
            if res:
                r0 = res[0]; abstract = r0.get("abstractText", "") or ""
                pmcid = pmcid or r0.get("pmcid", "") or ""
                if r0.get("source") == "PPR":
                    ppr = r0.get("id", "")
                    x = get(f"{EPMC}/{ppr}/fullTextXML")
                    if x.status_code == 200 and len(x.text) > 5000:
                        paras = strip(x.text); chars = sum(map(len, paras))
                        if chars > best[0]: best = (chars, f"europepmc_preprint:{ppr}", paras)
        except Exception as e:
            log["note"] += f"epmc_search:{type(e).__name__} "
    if best[0] < 8000 and doi.startswith("10.1101/"):
        try:
            d = get(f"https://api.biorxiv.org/details/biorxiv/{doi}").json().get("collection", [])
            jx = d[-1].get("jatsxml") if d else None
            if jx:
                x = get(jx)
                if x.status_code == 200 and len(x.text) > 5000:
                    paras = strip(x.text); chars = sum(map(len, paras))
                    if chars > best[0]: best = (chars, "biorxiv_jats", paras)
        except Exception as e:
            log["note"] += f"biorxiv:{type(e).__name__} "
    log["pmcid"] = pmcid; log["seconds"] = round(time.time() - t0, 1)
    if best[0] >= 8000:
        log.update(route=best[1], status="full_text", chars=best[0]); return log, best[2]
    if best[0] > 0:
        log.update(route=best[1], status="fragment_only", chars=best[0]); return log, best[2]
    if abstract:
        paras = [re.sub(r"<[^>]+>", " ", abstract)]
        log.update(route="europepmc_abstract", status="abstract_only", chars=len(paras[0])); return log, paras
    return log, []

all_dois = sorted({d for c in cands for d in c["refs"].split(";") if d})
print("n dois", len(all_dois), "candidates without a parsed DOI:", sum(1 for c in cands if not c["refs"]), flush=True)
texts, retr = {}, []
ex = ThreadPoolExecutor(max_workers=8)
futs = {d: ex.submit(fetch_source, d) for d in all_dois}
for d, fu in futs.items():
    try:
        log, paras = fu.result(timeout=900)
    except FTimeout:
        log, paras = dict(doi=d, route="", pmcid="", status="error", chars=0, note="wall-clock 900 s exceeded", seconds=900), []
    except Exception as e:
        log, paras = dict(doi=d, route="", pmcid="", status="error", chars=0, note=f"{type(e).__name__}:{e}"[:200], seconds=0), []
    texts[d] = paras; retr.append(log)
    if paras:
        with gzip.open(ROOT / "fulltext" / (re.sub(r"[^A-Za-z0-9]+", "_", d) + ".txt.gz"), "wt", encoding="utf-8") as f:
            f.write("\n".join(paras))
    print(d, log["status"], log["route"], log["chars"], log.get("seconds"), log.get("note", ""), flush=True)
tsv("source_retrieval.tsv", retr)

VOC = re.compile(r"anion|cation|chlorid|\bCl\b|Cl-|Cl\u2212|sodium|\bNa\+|potassium|\bK\+|proton|reversal potential|\bErev\b|\bE_?rev\b|permeab|selectiv|ion substitution|conduct", re.I)
def norm(s): return re.sub(r"[^a-z0-9]", "", s.lower())
status_of = {l["doi"]: l["status"] for l in retr}
snips = []
for c in cands:
    al = [a for a in c["aliases"].split("|") if a]
    for d in (c["refs"].split(";") if c["refs"] else [""]):
        paras = texts.get(d, [])
        hits = []
        for i, p in enumerate(paras):
            np_ = norm(p)
            m = [a for a in al if (re.search(r"(?<![A-Za-z0-9])" + re.escape(a) + r"(?![A-Za-z0-9])", p) if len(a) >= 3 else False) or (len(norm(a)) >= 5 and norm(a) in np_)]
            if m:
                v = len(VOC.findall(p)); hits.append((v, i, m, p))
        hits.sort(key=lambda h: (-h[0], h[1]))
        snips.append(dict(id=c["id"], symbol=c["symbol"], label=c["currents"], doi=d or "NO_DOI_PARSED", source_status=status_of.get(d, "no_doi"),
                          n_alias_paragraphs=len(hits),
                          snippets=" || ".join(f"[p{i}|{','.join(m)}|vocab{v}] {p[:650]}" for v, i, m, p in hits[:4])))
tsv("snippets.tsv", snips)
sys.stdout.flush()
(ROOT / "runtime.json").write_text(json.dumps(dict(
    started_utc=datetime.now(timezone.utc).isoformat(), python=sys.version, platform=platform.platform(),
    workbook_sha256=sha, candidate_counts=counts, n_dois=len(all_dois),
    protocol="protocol/selectivity_transfer.md"), indent=2))

os._exit(0)
