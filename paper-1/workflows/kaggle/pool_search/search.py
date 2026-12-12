"""Retrieve raw NCBI evidence for the sequence-pool availability test (protocol/stage_decomposition.md).

The protocol was frozen before this job ran. This job submits date-limited remote BLAST searches with the two focal
rhodopsin domains as queries, runs date-limited Entrez checks, and stores every response exactly as returned with its
request parameters and SHA-256. pool_analysis.py (no internet) applies the decision rules to these files.

The in-job Tier A count below only drives the two conditional steps written in the protocol (strict TBLASTN reruns and
the yearly first-appearance loop). Requests carry a generic tool name and no personal or project identifiers.
Needs internet. Runs on Kaggle CPU.
"""
import csv
import gzip
import hashlib
import json
import platform
import re
import time
from datetime import date, datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

inp, out = Path("/kaggle/input"), Path("/kaggle/working")
if not inp.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

START = time.time()
BUDGET_SECONDS = 7.5 * 3600  # stop launching new BLAST jobs after this; recorded in the manifest
TOOL = "seq-date-audit"
BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FOCALS = {"CrChR1": "zenodo15044377:full_channelrhodopsins:CHR00351",
          "CrChR2": "zenodo15044377:full_channelrhodopsins:CHR00340"}
EXPECT = 0.001
MIN_ID, MIN_COV = 0.30, 0.70      # protocol primary thresholds
FETCH_ID, FETCH_COV = 0.25, 0.50  # superset whose metadata is retrieved, so stricter or looser reads need no new request
LIBERAL = {"CrChR1": date(2002, 6, 28), "CrChR2": date(2003, 11, 13)}
STRICT = {"CrChR1": date(2001, 6, 28), "CrChR2": date(2002, 11, 13)}
CONTROL = {"CrChR1": date(2001, 6, 28), "CrChR2": date(2002, 3, 1)}
LOG = []


def log(*args):
    line = datetime.now(timezone.utc).strftime("%H:%M:%S ") + " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


def source(name):
    hits = sorted(inp.rglob(name))
    if len(hits) != 1:
        raise SystemExit(f"Expected exactly one {name}, found {len(hits)}: {hits}")
    return hits[0]


def sha(data):
    return hashlib.sha256(data).hexdigest()


session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(total=3, backoff_factor=2, allowed_methods=None,
                                                         status_forcelist=(429, 500, 502, 503, 504))))
_last = {"eutils": 0.0, "blast": 0.0}


def pause(kind, gap):
    delay = gap - (time.time() - _last[kind])
    if delay > 0:
        time.sleep(delay)
    _last[kind] = time.time()


def eutils(path, params, post=False):
    pause("eutils", 0.4)
    params = dict(params, tool=TOOL)
    if post:
        r = session.post(EUTILS + path, data=params, timeout=(15, 180))
    else:
        r = session.get(EUTILS + path, params=params, timeout=(15, 180))
    r.raise_for_status()
    return r


# Queries: the two aligned rhodopsin domains from the registry.
domains = {}
for section in source("domains.fasta").read_text().split(">")[1:]:
    key, *seq = section.splitlines()
    domains[key] = "".join(seq).strip()
with source("registry.tsv").open() as stream:
    registry = {r["id"]: r for r in csv.DictReader(stream, delimiter="\t")}
queries = {label: domains[key] for label, key in FOCALS.items()}
for label, key in FOCALS.items():
    if len(queries[label]) != int(registry[key]["domain_length"]):
        raise SystemExit(f"Domain length mismatch for {label}")
qlen = {label: len(seq) for label, seq in queries.items()}
fasta = "".join(f">{label}\n{seq}\n" for label, seq in queries.items())
(out / "queries.fasta").write_text(fasta)
log("queries", {k: v for k, v in qlen.items()})

# ---------------------------------------------------------------- metadata (esummary + taxonomy)
meta = {"protein": {}, "nuccore": {}}
taxonomy = {}


def esummary_docs(db, ids):
    docs = []
    for i in range(0, len(ids), 100):
        batch = ids[i:i + 100]
        try:
            data = eutils("esummary.fcgi", dict(db=db, id=",".join(batch), retmode="json"), post=True).json()["result"]
            docs += [data[u] for u in data.get("uids", []) if "error" not in data[u]]
        except Exception as error:  # batch with an unresolvable id: retry one at a time
            log("esummary batch failed", db, repr(error)[:120])
            for one in batch:
                try:
                    data = eutils("esummary.fcgi", dict(db=db, id=one, retmode="json"), post=True).json()["result"]
                    docs += [data[u] for u in data.get("uids", []) if "error" not in data[u]]
                except Exception as inner:
                    log("esummary failed", db, one, repr(inner)[:120])
    return docs


def keep(doc):
    return dict(found=True, accessionversion=doc.get("accessionversion"), createdate=doc.get("createdate"),
                updatedate=doc.get("updatedate"), taxid=str(doc.get("taxid", "")), organism=doc.get("organism"),
                title=doc.get("title"), slen=doc.get("slen"), uid=doc.get("uid"))


def resolve(db, accessions):
    todo = sorted({a for a in accessions if a not in meta[db]})
    for doc in esummary_docs(db, todo):
        record = keep(doc)
        for a in todo:
            if a == record["accessionversion"] or a.split(".")[0] == (record["accessionversion"] or "").split(".")[0]:
                meta[db].setdefault(a, record)
    for a in todo:
        meta[db].setdefault(a, dict(found=False))
    taxids = sorted({m["taxid"] for m in meta[db].values() if m.get("found") and m["taxid"]} - set(taxonomy))
    for i in range(0, len(taxids), 100):
        root = ET.fromstring(eutils("efetch.fcgi", dict(db="taxonomy", id=",".join(taxids[i:i + 100]), retmode="xml"),
                                    post=True).content)
        for taxon in root.findall("Taxon"):
            entry = dict(name=taxon.findtext("ScientificName"), lineage=taxon.findtext("Lineage") or "")
            taxonomy[taxon.findtext("TaxId")] = entry
            for aka in taxon.findall("AkaTaxIds/TaxId"):
                taxonomy[aka.text] = entry


def tier(record):
    entry = taxonomy.get(record.get("taxid"), {})
    names = {x.strip() for x in (entry.get("lineage", "") + ";" + entry.get("name", "")).split(";")}
    if "Chlorophyta" in names:
        return "A"
    return "B" if "Eukaryota" in names else "C"


def created(record):
    return datetime.strptime(record["createdate"][:10], "%Y/%m/%d").date()


# ---------------------------------------------------------------- BLAST parsing
ACC = re.compile(r"^(?:[A-Z]{2}_)?[A-Z]{1,6}\d{5,9}(?:\.\d+)?$|^\d[A-Z0-9]{3}_[A-Za-z0-9]$")


def accession(hit_id, fallback):
    for token in (hit_id or "").split("|"):
        if ACC.match(token):
            return token
    return fallback


def union_length(spans):
    total, end = 0, None
    for a, b in sorted(spans):
        if end is None or a > end:
            total += b - a + 1
            end = b
        elif b > end:
            total += b - end
            end = b
    return total


def parse_blast(xml):
    root = ET.fromstring(xml)
    labels = list(queries)
    rows = []
    for order, iteration in enumerate(root.iter("Iteration")):
        label = (iteration.findtext("Iteration_query-def") or "").split()[0] if iteration.findtext("Iteration_query-def") else ""
        label = label if label in queries else labels[order]
        for hit in iteration.iter("Hit"):
            spans, identical, aligned, best = [], 0, 0, None
            for hsp in hit.iter("Hsp"):
                evalue = float(hsp.findtext("Hsp_evalue"))
                if evalue > EXPECT:
                    continue
                a, b = sorted((int(hsp.findtext("Hsp_query-from")), int(hsp.findtext("Hsp_query-to"))))
                spans.append((a, b))
                identical += int(hsp.findtext("Hsp_identity"))
                aligned += int(hsp.findtext("Hsp_align-len"))
                best = evalue if best is None else min(best, evalue)
            if spans:
                rows.append(dict(query=label, acc=accession(hit.findtext("Hit_id"), hit.findtext("Hit_accession")),
                                 hit_id=hit.findtext("Hit_id"), title=hit.findtext("Hit_def"),
                                 identity=identical / aligned, coverage=union_length(spans) / qlen[label],
                                 hsps=len(spans), best_evalue=best))
    return root.findtext("BlastOutput_version"), rows


def is_cr(record):
    return (record.get("organism") or "").startswith("Chlamydomonas reinhardtii")


def tier_a_count(db, rows, cutoff):
    n = 0
    for r in rows:
        m = meta[db].get(r["acc"], {})
        if (r["identity"] >= MIN_ID and r["coverage"] >= MIN_COV and m.get("found") and not is_cr(m)
                and created(m) <= cutoff and tier(m) == "A"):
            n += 1
    return n


# ---------------------------------------------------------------- remote BLAST
manifest = []
job_rows = {}


def blast_job(label, program, database, cutoff, hitlist):
    db = "protein" if program == "blastp" else "nuccore"
    entrez = f"1900/01/01:{cutoff:%Y/%m/%d}[PDAT]"
    record = dict(label=label, program=program, database=database, cutoff=cutoff.isoformat(), entrez_query=entrez,
                  hitlist=hitlist, expect=EXPECT, status="not_run", attempts=0, rid="", submitted_utc="",
                  finished_utc="", ncbi_date_header="", xml_bytes="", xml_sha256="", blast_version="",
                  rows_parsed="", metadata_requested="", tier_a_30_70="")
    manifest.append(record)
    if time.time() - START > BUDGET_SECONDS:
        record["status"] = "skipped_time_budget"
        log(label, "skipped: time budget")
        return None
    for attempt in range(1, 4):
        record["attempts"] = attempt
        try:
            pause("blast", 12)
            record["submitted_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
            put = session.post(BLAST, data=dict(CMD="Put", PROGRAM=program, DATABASE=database, QUERY=fasta,
                                                EXPECT=EXPECT, HITLIST_SIZE=hitlist, ENTREZ_QUERY=entrez,
                                                FORMAT_TYPE="XML", TOOL=TOOL), timeout=(15, 180))
            put.raise_for_status()
            rid = re.search(r"RID = (\S+)", put.text)
            rtoe = re.search(r"RTOE = (\d+)", put.text)
            if not rid:
                raise RuntimeError("no RID in response: " + re.sub(r"\s+", " ", put.text)[:300])
            record["rid"] = rid.group(1)
            log(label, "submitted", record["rid"], "attempt", attempt)
            time.sleep(max(15, min(int(rtoe.group(1)) if rtoe else 30, 120)))
            began = time.time()
            while True:
                pause("blast", 12)
                info = session.get(BLAST, params=dict(CMD="Get", FORMAT_OBJECT="SearchInfo", RID=record["rid"],
                                                      TOOL=TOOL), timeout=(15, 90)).text
                status = re.search(r"Status=(\w+)", info)
                status = status.group(1) if status else "NO_STATUS"
                if status == "READY":
                    break
                if status in ("FAILED", "UNKNOWN"):
                    raise RuntimeError("BLAST status " + status)
                if time.time() - began > 3600:
                    raise RuntimeError("job exceeded 60 minutes")
                time.sleep(60)
            pause("blast", 12)
            get = session.get(BLAST, params=dict(CMD="Get", RID=record["rid"], FORMAT_TYPE="XML", ALIGNMENTS=hitlist,
                                                 DESCRIPTIONS=hitlist, HITLIST_SIZE=hitlist, TOOL=TOOL),
                              timeout=(15, 600))
            get.raise_for_status()
            if not get.content.lstrip().startswith(b"<?xml"):
                raise RuntimeError("response is not XML: " + re.sub(r"\s+", " ", get.text)[:300])
            version, rows = parse_blast(get.content)
            with gzip.open(out / f"blast_{label}.xml.gz", "wb") as stream:
                stream.write(get.content)
            record.update(finished_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                          ncbi_date_header=get.headers.get("date", ""), xml_bytes=len(get.content),
                          xml_sha256=sha(get.content), blast_version=version, rows_parsed=len(rows))
            wanted = sorted({r["acc"] for r in rows if r["identity"] >= FETCH_ID and r["coverage"] >= FETCH_COV and r["acc"]})
            record["metadata_requested"] = len(wanted)
            resolve(db, wanted)
            record["tier_a_30_70"] = tier_a_count(db, rows, cutoff)
            record["status"] = "complete"
            job_rows[label] = rows
            log(label, "complete", len(rows), "rows,", len(wanted), "metadata requested, Tier A", record["tier_a_30_70"])
            return rows
        except Exception as error:
            record["status"] = "error: " + repr(error)[:300]
            log(label, "attempt", attempt, "failed:", repr(error)[:300])
            time.sleep(60)
    return None


def run(label, program, database, cutoff, hitlist):
    rows = blast_job(label, program, database, cutoff, hitlist)
    save_state()
    return rows


def save_state():
    fields = list(manifest[0])
    with (out / "job_manifest.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    (out / "metadata_protein.json").write_text(json.dumps(meta["protein"], indent=1))
    (out / "metadata_nuccore.json").write_text(json.dumps(meta["nuccore"], indent=1))
    (out / "taxonomy.json").write_text(json.dumps(taxonomy, indent=1))
    (out / "search_log.txt").write_text("\n".join(LOG))


# ---------------------------------------------------------------- 1. Entrez date checks and text search
pdat_checks = []
for acc, before, on in (("AF385748", date(2001, 10, 1), date(2001, 10, 2)), ("AB058891", date(2002, 3, 25), date(2002, 3, 26))):
    for d in (before, on):
        term = f"{acc}[ACCN] AND 1900/01/01:{d:%Y/%m/%d}[PDAT]"
        count = int(eutils("esearch.fcgi", dict(db="nuccore", term=term, retmode="json")).json()["esearchresult"]["count"])
        pdat_checks.append(dict(term=term, count=count))
        log("PDAT check", term, count)
(out / "pdat_checks.json").write_text(json.dumps(pdat_checks, indent=1))

OPSIN = ("(opsin[All Fields] OR rhodopsin[All Fields] OR channelrhodopsin[All Fields] OR channelopsin[All Fields] "
         "OR chlamyopsin[All Fields])")
text_search = []
for db in ("protein", "nuccore"):
    for label, cutoff in LIBERAL.items():
        term = f"Chlorophyta[Organism] AND {OPSIN} AND 1900/01/01:{cutoff:%Y/%m/%d}[PDAT]"
        result = eutils("esearch.fcgi", dict(db=db, term=term, retmax=5000, retmode="json")).json()["esearchresult"]
        ids = result["idlist"]
        docs = esummary_docs(db, ids)
        records = [keep(d) for d in docs]
        for r in records:
            meta[db].setdefault(r["accessionversion"], r)
        resolve(db, [r["accessionversion"] for r in records])
        text_search.append(dict(db=db, focal=label, cutoff=cutoff.isoformat(), term=term, count=int(result["count"]),
                                returned=len(ids), records=[dict(r, tier=tier(r)) for r in records]))
        log("text search", db, label, "count", result["count"])
(out / "text_search.json").write_text(json.dumps(text_search, indent=1))

# ---------------------------------------------------------------- 2. BLASTP against nr (gates first)
tier_a_by_cutoff = {}
for label, cutoff in LIBERAL.items():
    rows = run(f"blastp_nr_{cutoff}", "blastp", "nr", cutoff, 1000)
    tier_a_by_cutoff[("blastp", "nr", cutoff)] = tier_a_count("protein", rows, cutoff) if rows is not None else None
for cutoff in sorted({*CONTROL.values(), *STRICT.values()}):
    run(f"blastp_nr_{cutoff}", "blastp", "nr", cutoff, 1000)

# ---------------------------------------------------------------- 3. TBLASTN against nucleotide databases
for database in ("nt", "est_others", "gss"):
    for label, cutoff in LIBERAL.items():
        rows = run(f"tblastn_{database}_{cutoff}", "tblastn", database, cutoff, 500)
        tier_a_by_cutoff[("tblastn", database, cutoff)] = tier_a_count("nuccore", rows, cutoff) if rows is not None else None
    # strict reruns only where the liberal search found a Tier A record (protocol)
    for label in LIBERAL:
        if tier_a_by_cutoff.get(("tblastn", database, LIBERAL[label])):
            run(f"tblastn_{database}_{STRICT[label]}", "tblastn", database, STRICT[label], 500)

# ---------------------------------------------------------------- 4. First-appearance loop (only if no Tier A by 2003-11-13)
liberal_hits = [v for k, v in tier_a_by_cutoff.items() if k[2] in LIBERAL.values()]
first_year = None
if not any(liberal_hits):
    for year in range(2004, 2013):
        cutoff = date(year, 12, 31)
        rows = run(f"blastp_nr_{cutoff}", "blastp", "nr", cutoff, 1000)
        if rows is not None and tier_a_count("protein", rows, cutoff):
            first_year = year
            break

save_state()
summary = dict(protocol="protocol/stage_decomposition.md", tier_a_by_job={f"{k[0]}|{k[1]}|{k[2]}": v for k, v in tier_a_by_cutoff.items()},
               first_year_loop_run=not any(liberal_hits), first_year_with_tier_a_after_2003=first_year,
               jobs=len(manifest), jobs_complete=sum(m["status"] == "complete" for m in manifest),
               runtime_minutes=round((time.time() - START) / 60, 1), python=platform.python_version(),
               requests=requests.__version__, tool_name_sent=TOOL)
(out / "search_summary.json").write_text(json.dumps(summary, indent=2))
log(json.dumps(summary, indent=2))
