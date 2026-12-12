"""Apply the frozen decision rules of protocol/stage_decomposition.md to the stored pool-search evidence.

Reads the raw BLAST XML, Entrez metadata and taxonomy saved by farazsha/optoevolution-pool-search (no internet),
checks the integrity of every response against its SHA-256, evaluates gates G1 to G3, applies rules R1 to R3,
and writes sensitivity, calibration and exposure tables. Thresholds below are the protocol values.
"""
import csv
import gzip
import hashlib
import json
import platform
import re
from collections import Counter, defaultdict
from datetime import date, datetime
from pathlib import Path
from xml.etree import ElementTree as ET

inp, out = Path("/kaggle/input"), Path("/kaggle/working")
if not inp.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

EXPECT = 0.001
THETA, COVER = 0.30, 0.70
THETAS, COVERS = (0.25, 0.30, 0.40, 0.50), (0.50, 0.70, 0.90)
FOCAL_ID, FOCAL_COV = 0.99, 0.95
FOCALS = {"CrChR1": "CHR00351", "CrChR2": "CHR00340"}  # alignment keys
LIBERAL = {"CrChR1": date(2002, 6, 28), "CrChR2": date(2003, 11, 13)}
DATABASES = ("nr", "nt", "est_others", "gss")


def source(name):
    hits = sorted(inp.rglob(name))
    if len(hits) != 1:
        raise SystemExit(f"Expected exactly one {name}, found {len(hits)}: {hits}")
    return hits[0]


def tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(name, rows, fields=None):
    fields = fields or (list(rows[0]) if rows else ["empty"])
    with (out / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------- inputs
manifest = tsv(source("job_manifest.tsv"))
meta = {"protein": json.loads(source("metadata_protein.json").read_text()),
        "nuccore": json.loads(source("metadata_nuccore.json").read_text())}
taxonomy = json.loads(source("taxonomy.json").read_text())
text_search = json.loads(source("text_search.json").read_text())
pdat_checks = json.loads(source("pdat_checks.json").read_text())
search_summary = json.loads(source("search_summary.json").read_text())
queries = {}
for section in source("queries.fasta").read_text().split(">")[1:]:
    label, *seq = section.splitlines()
    queries[label.strip()] = "".join(seq)
qlen = {k: len(v) for k, v in queries.items()}


def tier(record):
    entry = taxonomy.get(record.get("taxid"), {})
    names = {x.strip() for x in (entry.get("lineage", "") + ";" + entry.get("name", "")).split(";")}
    if "Chlorophyta" in names:
        return "A"
    return "B" if "Eukaryota" in names else "C"


def created(record):
    return datetime.strptime(record["createdate"][:10], "%Y/%m/%d").date()


def is_cr(record):
    return (record.get("organism") or "").startswith("Chlamydomonas reinhardtii")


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


ACC = re.compile(r"^(?:[A-Z]{2}_)?[A-Z]{1,6}\d{5,9}(?:\.\d+)?$|^\d[A-Z0-9]{3}_[A-Za-z0-9]$")


def accession(hit_id, fallback):
    for token in (hit_id or "").split("|"):
        if ACC.match(token):
            return token
    return fallback


def parse_blast(xml):
    root = ET.fromstring(xml)
    labels = list(queries)
    rows, hits_per_query = [], {}
    for order, iteration in enumerate(root.iter("Iteration")):
        name = (iteration.findtext("Iteration_query-def") or "").split()
        label = name[0] if name and name[0] in queries else labels[order]
        hits = list(iteration.iter("Hit"))
        hits_per_query[label] = len(hits)
        for hit in hits:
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
                                 title=hit.findtext("Hit_def"), identity=identical / aligned,
                                 coverage=union_length(spans) / qlen[label], hsps=len(spans), best_evalue=best))
    return root.findtext("BlastOutput_version"), rows, hits_per_query


# ---------------------------------------------------------------- parse every stored job, verify hashes
jobs, records, integrity = {}, [], {}
for m in manifest:
    label, cutoff = m["label"], date.fromisoformat(m["cutoff"])
    job = dict(m, cutoff_date=cutoff, db="protein" if m["program"] == "blastp" else "nuccore", rows=[], hits_per_query={})
    jobs[label] = job
    if m["status"] != "complete":
        continue
    path = source(f"blast_{label}.xml.gz")
    xml = gzip.decompress(path.read_bytes())
    integrity[label] = hashlib.sha256(xml).hexdigest() == m["xml_sha256"]
    version, rows, per_query = parse_blast(xml)
    job["rows"], job["hits_per_query"] = rows, per_query
    job["truncated"] = any(v >= int(m["hitlist"]) for v in per_query.values())
    for r in rows:
        info = meta[job["db"]].get(r["acc"], {})
        rec = dict(job=label, program=m["program"], database=m["database"], cutoff=cutoff.isoformat(), **r,
                   found=bool(info.get("found")), organism=info.get("organism", ""), created=info.get("createdate", ""),
                   tier=tier(info) if info.get("found") else "", is_cr=is_cr(info) if info.get("found") else False,
                   description=info.get("title", ""), fetched=r["acc"] in meta[job["db"]])
        rec["created_ok"] = bool(info.get("found")) and created(info) <= cutoff
        records.append(rec)


def eligible(rec, theta=THETA, cover=COVER):
    return (rec["found"] and not rec["is_cr"] and rec["created_ok"] and rec["identity"] >= theta
            and rec["coverage"] >= cover)


def is_focal_hit(rec, label):
    return rec["query"] == label and rec["identity"] >= FOCAL_ID and rec["coverage"] >= FOCAL_COV and rec["is_cr"]


# ---------------------------------------------------------------- gates
liberal_jobs = {}
for focal, cutoff in LIBERAL.items():
    for database in DATABASES:
        program = "blastp" if database == "nr" else "tblastn"
        label = f"{program}_{database}_{cutoff}"
        liberal_jobs[label] = (focal, cutoff)
required_complete = {label: jobs.get(label, {}).get("status") == "complete" for label in liberal_jobs}

g1 = {}
for focal, cutoff in LIBERAL.items():
    label = f"blastp_nr_{cutoff}"
    expected = ["CrChR1"] if focal == "CrChR1" else ["CrChR1", "CrChR2"]
    g1[label] = {e: any(is_focal_hit(r, e) and r["job"] == label for r in records) for e in expected}
G1 = all(all(v.values()) for v in g1.values())

late = [r for r in records if r["found"] and not r["created_ok"]]
G2 = not late

numeric = [r for r in records if r["identity"] >= THETA and r["coverage"] >= COVER]
unresolved = [r for r in numeric if not r["found"] and jobs[r["job"]]["cutoff_date"] in LIBERAL.values()]
G3 = all(required_complete.values()) and not unresolved
integrity_ok = all(integrity.values()) and len(integrity) == sum(m["status"] == "complete" for m in manifest)
gates = dict(G1_focal_recovered=G1, G1_detail=g1, G2_no_late_records=G2, G2_late_records=len(late),
             G3_required_jobs_complete=all(required_complete.values()), G3_required_detail=required_complete,
             G3_unresolved_numeric_hits=len(unresolved), response_hashes_match=integrity_ok)
all_gates = G1 and G2 and G3 and integrity_ok

# ---------------------------------------------------------------- decision at the liberal cutoffs
decision_rows = []
for label, (focal, cutoff) in liberal_jobs.items():
    job_records = [r for r in records if r["job"] == label]
    for t in ("A", "B", "C"):
        accs = {r["acc"] for r in job_records if eligible(r) and r["tier"] == t}
        orgs = {r["organism"] for r in job_records if eligible(r) and r["tier"] == t}
        decision_rows.append(dict(job=label, focal=focal, cutoff=cutoff.isoformat(), tier=t,
                                  eligible_records=len(accs), eligible_organisms=len(orgs),
                                  organisms="; ".join(sorted(orgs))[:400]))
tier_a_liberal = sum(d["eligible_records"] for d in decision_rows if d["tier"] == "A")
decision = "R3" if not all_gates else ("R2" if tier_a_liberal else "R1")
write_tsv("decision_by_job.tsv", decision_rows)

# ---------------------------------------------------------------- sensitivity over identity, coverage and strict cutoffs
sensitivity = []
for label, job in jobs.items():
    if job["status"] != "complete":
        continue
    job_records = [r for r in records if r["job"] == label]
    for theta in THETAS:
        for cover in COVERS:
            row = dict(job=label, cutoff=job["cutoff"], theta=theta, coverage=cover)
            for t in ("A", "B", "C"):
                row[f"tier_{t}_records"] = len({r["acc"] for r in job_records if eligible(r, theta, cover) and r["tier"] == t})
            row["tier_A_organisms"] = "; ".join(sorted({r["organism"] for r in job_records
                                                         if eligible(r, theta, cover) and r["tier"] == "A"}))[:300]
            sensitivity.append(row)
write_tsv("sensitivity.tsv", sensitivity)

# ---------------------------------------------------------------- record tables
keep_fields = ["job", "program", "database", "cutoff", "query", "acc", "identity", "coverage", "best_evalue", "hsps",
               "organism", "tier", "created", "created_ok", "found", "is_cr", "description"]
broad = [r for r in records if r["identity"] >= 0.25 and r["coverage"] >= 0.5]
write_tsv("hit_records.tsv", sorted(broad, key=lambda r: (r["job"], -r["identity"])), keep_fields)
within = [r for r in records if r["is_cr"] and r["identity"] >= THETA and r["coverage"] >= COVER and r["created_ok"]
          and jobs[r["job"]]["cutoff_date"] in LIBERAL.values()]
write_tsv("within_species_creinhardtii.tsv", sorted(within, key=lambda r: (r["job"], -r["identity"])), keep_fields)

# ---------------------------------------------------------------- first appearance of an eligible Tier A record
eligible_a = [r for r in records if eligible(r) and r["tier"] == "A"]
first = min(eligible_a, key=lambda r: created({"createdate": r["created"]})) if eligible_a else None
yearly = sorted((j["cutoff_date"], l) for l, j in jobs.items() if re.fullmatch(r"blastp_nr_\d{4}-12-31", l)
                and j["status"] == "complete")
first_year_analysis = None
for cutoff, label in yearly:
    if any(eligible(r) and r["tier"] == "A" for r in records if r["job"] == label):
        first_year_analysis = cutoff.year
        break
first_appearance = dict(
    earliest_eligible_tier_a=None if first is None else dict(accession=first["acc"], organism=first["organism"],
                                                              created=first["created"], description=first["description"],
                                                              job=first["job"], identity=first["identity"]),
    yearly_jobs_run=[c.isoformat() for c, _ in yearly], first_year_with_tier_a_in_loop=first_year_analysis,
    in_job_loop_year=search_summary.get("first_year_with_tier_a_after_2003"),
    loop_agreement=(first_year_analysis == search_summary.get("first_year_with_tier_a_after_2003")))

# ---------------------------------------------------------------- negative controls and PDAT agreement (observations)
observations = {}
for label, focal in (("blastp_nr_2001-06-28", "CrChR1"), ("blastp_nr_2002-03-01", "CrChR2")):
    if jobs.get(label, {}).get("status") == "complete":
        found = [r for r in records if r["job"] == label and is_focal_hit(r, focal)]
        observations[label] = dict(focal=focal, focal_record_present=bool(found),
                                   earliest_created=min((r["created"] for r in found), default=None))
focal_first = {}
for focal in LIBERAL:
    hits = [r for r in records if is_focal_hit(r, focal) and r["created"]]
    focal_first[focal] = dict(earliest_created_in_nr_hits=min((r["created"] for r in hits), default=None),
                              accessions=sorted({r["acc"] for r in hits})[:10])
observations["focal_first_public_records"] = focal_first
observations["pdat_checks"] = pdat_checks

# ---------------------------------------------------------------- text-search complement
text_rows = []
for t in text_search:
    organisms = Counter()
    for r in t["records"]:
        organisms[r.get("organism", "")] += 1
    non_cr_a = [r for r in t["records"] if r.get("tier") == "A" and not is_cr(r)]
    text_rows.append(dict(db=t["db"], focal=t["focal"], cutoff=t["cutoff"], count=t["count"], returned=t["returned"],
                          tier_a_non_creinhardtii=len(non_cr_a),
                          creinhardtii=sum(is_cr(r) for r in t["records"]),
                          organisms="; ".join(f"{k} ({v})" for k, v in organisms.most_common(12))))
    for r in non_cr_a:
        r.update(focal=t["focal"], db=t["db"])
write_tsv("text_search_summary.tsv", text_rows)
write_tsv("text_search_tier_a_records.tsv",
          [dict(db=t["db"], focal=t["focal"], accession=r["accessionversion"], organism=r["organism"], created=r["createdate"],
                title=r["title"]) for t in text_search for r in t["records"] if r.get("tier") == "A" and not is_cr(r)])

# ---------------------------------------------------------------- calibration: identity of known chlorophyte family members to each focal
registry = {r["source_id"]: r for r in tsv(source("registry.tsv"))}
alignment = {}
for section in source("linsi.faa").read_text().split(">")[1:]:
    key, *seq = section.splitlines()
    alignment[key] = "".join(seq)
species = {k: tuple(r["species"].split()[:2]) for k, r in registry.items()}
lengths = {k: len(v.replace("-", "")) for k, v in alignment.items()}
family_name = registry[FOCALS["CrChR1"]]["family"]
family = sorted(k for k in alignment if registry[k]["family"] == family_name)
calibration = {}
for focal, fid in FOCALS.items():
    identities, unmatched = [], 0
    for other in family:
        if other == fid or species[other] == species[fid]:
            continue
        pairs = [(a, b) for a, b in zip(alignment[fid], alignment[other]) if "-" not in (a, b)]
        if not pairs or len(pairs) / min(lengths[fid], lengths[other]) < 0.7:
            unmatched += 1
            continue
        identities.append(sum(a == b for a, b in pairs) / len(pairs))
    identities.sort()
    n = len(identities)
    q = lambda p: identities[min(n - 1, int(p * n))]
    calibration[focal] = dict(records_compared=n, records_without_estimate=unmatched, min=identities[0],
                              p05=q(0.05), p25=q(0.25), median=q(0.5), p75=q(0.75), max=identities[-1],
                              below_25=sum(x < 0.25 for x in identities), below_30=sum(x < 0.30 for x in identities),
                              below_40=sum(x < 0.40 for x in identities))

# ---------------------------------------------------------------- exposure table from the dated registry
dated = tsv(source("dated_registry.tsv"))
exposure = []
for r in dated:
    if r["symbol"] in FOCALS or not r["earliest_primary_assay_located"]:
        continue
    exposure.append(dict(id=r["id"].split(":")[-1], species=r["species"], symbol=r["symbol"],
                         sequence_public=r["earliest_sequence_located"], sequence_source=r["sequence_source"],
                         primary_assay=r["earliest_primary_assay_located"], primary_source=r["primary_source"],
                         days_sequence_to_assay=r["days_between_documented_sources"]))
exposure.sort(key=lambda r: r["primary_assay"])
write_tsv("exposure_non_focal_assays.tsv", exposure)

# ---------------------------------------------------------------- job table and results
job_rows = [dict(label=l, program=j["program"], database=j["database"], cutoff=j["cutoff"], status=j["status"],
                 hits_per_query=json.dumps(j["hits_per_query"]), truncated=j.get("truncated", ""),
                 rows_parsed=j["rows_parsed"], blast_version=j["blast_version"], rid=j["rid"],
                 ncbi_date=j["ncbi_date_header"]) for l, j in jobs.items()]
write_tsv("job_summary.tsv", job_rows)

results = dict(
    protocol="protocol/stage_decomposition.md", decision_rule_outcome=decision, gates=gates,
    thresholds=dict(identity=THETA, coverage=COVER, expect=EXPECT),
    tier_a_eligible_records_at_liberal_cutoffs=tier_a_liberal,
    decision_by_focal={f: {d["tier"]: d["eligible_records"] for d in decision_rows if d["focal"] == f and d["job"].endswith(str(c))}
                       for f, c in LIBERAL.items()},
    first_appearance=first_appearance, observations=observations, calibration=calibration,
    within_species_records=len({(r["job"], r["acc"]) for r in within}),
    jobs=dict(total=len(manifest), complete=sum(m["status"] == "complete" for m in manifest),
              incomplete=[m["label"] for m in manifest if m["status"] != "complete"],
              truncated=[l for l, j in jobs.items() if j.get("truncated")]),
    search_kernel_summary=search_summary, python=platform.python_version())
(out / "pool_results.json").write_text(json.dumps(results, indent=2, default=str))
print(json.dumps(results, indent=2, default=str))
