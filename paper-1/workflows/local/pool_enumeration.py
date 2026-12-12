"""Amendment 1 run: enumerate-and-align test of the sequence-pool availability question.

Implements protocol/stage_decomposition_amendment_1.md (written before this script ran). For each focal protein the
script enumerates every Entrez protein and nuccore record that is Chlorophyta, not Chlamydomonas reinhardtii, with an
Entrez publication date (PDAT) on or before the focal cutoff, downloads the sequences, aligns the two focal rhodopsin
domains locally (parasail Smith-Waterman, BLOSUM62, gap 11/1; six-frame translation for nucleotide records), and applies
the identity, coverage and create-date rules. Raw Entrez responses are stored gzip-compressed with SHA-256 digests.
Requests carry a generic tool name and no personal or project identifiers.

Usage: python -I pool_enumeration.py <repo_root>
Needs internet on the first run (responses are cached under results/pool_enumeration/raw) and the packages
requests, numpy and parasail.
"""
import csv
import gzip
import hashlib
import json
import math
import platform
import re
import sys
import time
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import parasail
import requests

ROOT = Path(sys.argv[1]).resolve()
OUT = ROOT / "results" / "pool_enumeration"
RAW = OUT / "raw"
RAW.mkdir(parents=True, exist_ok=True)
START = time.time()

TOOL = "seq-date-audit"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
LIBERAL = {"CrChR1": date(2002, 6, 28), "CrChR2": date(2003, 11, 13)}
STRICT = {"CrChR1": date(2001, 6, 28), "CrChR2": date(2002, 11, 13)}
MIN_ID, MIN_COV = 0.30, 0.70
THETAS, COVERS = (0.25, 0.30, 0.40, 0.50), (0.50, 0.70, 0.90)
EXPECT, LAMBDA, KK, NDB = 0.001, 0.267, 0.041, 1e10
GAPO, GAPE = 11, 1
SCREEN = 60          # raw score at or above which an alignment is listed in candidates.tsv
MAX_HSP = 8
FOCAL_ID, FOCAL_COV = 0.99, 0.95
BASE_TERM = "Chlorophyta[ORGN] NOT Chlamydomonas reinhardtii[ORGN]"
LOG = []


def log(*args):
    line = datetime.now(timezone.utc).strftime("%H:%M:%S ") + " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


# ---------------------------------------------------------------- queries
queries = {}
for block in (ROOT / "results" / "pool_search" / "queries.fasta").read_text().split(">")[1:]:
    name, *seq = block.splitlines()
    queries[name.strip()] = "".join(seq).strip()
assert set(queries) == {"CrChR1", "CrChR2"} and all(len(v) == 241 for v in queries.values())
profiles = {k: parasail.profile_create_16(v, parasail.blosum62) for k, v in queries.items()}
MINRAW = {k: math.ceil(math.log(KK * len(v) * NDB / EXPECT) / LAMBDA) for k, v in queries.items()}
log("queries", {k: len(v) for k, v in queries.items()}, "min raw score for E<=0.001 at 1e10 residues", MINRAW)

# ---------------------------------------------------------------- Entrez with on-disk cache of raw responses
session = requests.Session()
_last = [0.0]
manifest = []


def entrez(path, params):
    key = hashlib.sha256((path + json.dumps(params, sort_keys=True)).encode()).hexdigest()[:24]
    cache = RAW / f"{path.split('.')[0]}_{key}.gz"
    if cache.exists():
        content = gzip.decompress(cache.read_bytes())
    else:
        for attempt in range(5):
            delay = 0.4 - (time.time() - _last[0])
            if delay > 0:
                time.sleep(delay)
            _last[0] = time.time()
            try:
                r = session.post(EUTILS + path, data=dict(params, tool=TOOL), timeout=(15, 600))
                if r.status_code == 200:
                    content = r.content
                    break
                log("HTTP", r.status_code, path, "attempt", attempt + 1)
            except requests.RequestException as error:
                log("request error", repr(error)[:150], "attempt", attempt + 1)
            time.sleep(5 * (attempt + 1))
        else:
            raise SystemExit(f"Entrez request failed: {path} {str(params)[:200]}")
        cache.write_bytes(gzip.compress(content))
    manifest.append(dict(file=cache.name, path=path, sha256=hashlib.sha256(content).hexdigest(), bytes=len(content)))
    return content


def esearch(db, term, retmax=10000):
    data = json.loads(entrez("esearch.fcgi", dict(db=db, term=term, retmax=retmax, retmode="json")))["esearchresult"]
    return int(data["count"]), data["idlist"]


# ---------------------------------------------------------------- 1. date checks (observations)
pdat_checks = []
for term in ("AF385748[ACCN] AND 1900/01/01:2001/06/28[PDAT]", "AB058891[ACCN] AND 1900/01/01:2002/03/01[PDAT]",
             "AF385748[ACCN] AND 1900/01/01:2001/10/01[PDAT]", "AB058891[ACCN] AND 1900/01/01:2002/03/25[PDAT]"):
    count, _ = esearch("nuccore", term)
    pdat_checks.append(dict(term=term, count=count))
    log("PDAT check", term, count)

# ---------------------------------------------------------------- 2. enumeration windows (PDAT)
WINDOWS = [(date(1900, 1, 1), date(1999, 12, 31)), (date(2000, 1, 1), date(2000, 12, 31)),
           (date(2001, 1, 1), date(2001, 12, 31)), (date(2002, 1, 1), LIBERAL["CrChR1"]),
           (LIBERAL["CrChR1"] + timedelta(days=1), date(2002, 12, 31)), (date(2003, 1, 1), LIBERAL["CrChR2"])]
enumeration = []        # one row per final window
members = {}            # (db, uid) -> window end date


def enumerate_window(db, a, b):
    term = f"{BASE_TERM} AND {a:%Y/%m/%d}:{b:%Y/%m/%d}[PDAT]"
    count, ids = esearch(db, term)
    if count > 9000 and a < b:
        mid = a + (b - a) // 2
        enumerate_window(db, a, mid)
        enumerate_window(db, mid + timedelta(days=1), b)
        return
    enumeration.append(dict(db=db, start=a.isoformat(), end=b.isoformat(), count=count, ids=len(ids),
                            unique=len(set(ids)), complete=(count == len(ids) == len(set(ids)))))
    for uid in ids:
        members[(db, uid)] = b
    log("window", db, a, b, "count", count, "ids", len(ids))


for db in ("protein", "nuccore"):
    for a, b in WINDOWS:
        enumerate_window(db, a, b)

# ---------------------------------------------------------------- 3. positive-control records (C. reinhardtii, run 1 text search)
control_ids = {}
for entry in json.loads((ROOT / "results" / "pool_search" / "text_search.json").read_text(encoding="utf8")):
    for rec in entry["records"]:
        if (rec.get("organism") or "").startswith("Chlamydomonas reinhardtii"):
            control_ids[(entry["db"], str(rec["uid"]))] = rec["accessionversion"]
log("positive-control records", len(control_ids))

# ---------------------------------------------------------------- 4. esummary for every identifier
all_keys = sorted(set(members) | set(control_ids))
meta = {}
for db in ("protein", "nuccore"):
    ids = [uid for d, uid in all_keys if d == db]
    for i in range(0, len(ids), 200):
        batch = ids[i:i + 200]
        data = json.loads(entrez("esummary.fcgi", dict(db=db, id=",".join(batch), retmode="json")))["result"]
        for uid in data.get("uids", []):
            doc = data[uid]
            if "error" in doc:
                continue
            meta[(db, uid)] = dict(acc=doc.get("accessionversion"), created=(doc.get("createdate") or "")[:10],
                                   updated=(doc.get("updatedate") or "")[:10], taxid=str(doc.get("taxid", "")),
                                   organism=doc.get("organism"), title=doc.get("title"), slen=doc.get("slen"))
    log("esummary", db, len(ids), "requested,", sum(1 for k in meta if k[0] == db), "resolved")

# ---------------------------------------------------------------- 5. sequences (efetch FASTA)
sequences = {}


def fetch_sequences(db):
    ids = [uid for d, uid in all_keys if d == db and (d, uid) in meta]
    for i in range(0, len(ids), 100):
        batch = ids[i:i + 100]
        text = entrez("efetch.fcgi", dict(db=db, id=",".join(batch), rettype="fasta", retmode="text")).decode("ascii", "replace")
        entries = [e for e in text.split("\n>") if e.strip()]
        entries = [e.lstrip(">") for e in entries]
        by_acc = {}
        for e in entries:
            head, *body = e.split("\n")
            seq = "".join(body).replace(" ", "").strip()
            token = head.split()[0]
            pieces = [p for p in token.split("|") if p]
            # SwissProt headers read sp|Q41643.1|NAME, PDB headers pdb|1DLY|A, PRF headers prf||2115393A
            for key in {token, *pieces, "_".join(pieces[1:]) if len(pieces) > 2 else token}:
                by_acc.setdefault(key, seq)
        for uid in batch:
            acc = meta[(db, uid)]["acc"]
            seq = by_acc.get(acc) or by_acc.get(acc.split(".")[0])
            if seq:
                sequences[(db, uid)] = seq
    log("efetch", db, len(ids), "requested,", sum(1 for k in sequences if k[0] == db), "sequences")


for db in ("protein", "nuccore"):
    fetch_sequences(db)

# ---------------------------------------------------------------- 6. alignment
PROT = set("ARNDCQEGHILKMFPSTWYVBZX*")
CODONS = np.frombuffer(("KNKNTTTTRSRSIIMI" "QHQHPPPPRRRRLLLL" "EDEDAAAAGGGGVVVV" "*Y*YSSSS*CWCLFLF").encode(), dtype=np.uint8)
LUT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    LUT[ord(ch)] = i
    LUT[ord(ch.lower())] = i
LUT[ord("U")] = LUT[ord("u")] = 3


def clean_protein(seq):
    return "".join(c if c in PROT else "X" for c in seq.upper())


def six_frames(seq):
    arr = LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]
    rc = np.where(arr < 4, 3 - arr, 4)[::-1]
    frames = []
    for strand, a in (("+", arr), ("-", rc)):
        for f in range(3):
            n = (len(a) - f) // 3
            if n < 10:
                continue
            codons = a[f:f + 3 * n].reshape(n, 3)
            valid = (codons < 4).all(axis=1)
            idx = codons[:, 0].astype(np.int32) * 16 + codons[:, 1] * 4 + codons[:, 2]
            aa = np.where(valid, CODONS[np.minimum(idx, 63)], ord("X")).astype(np.uint8)
            frames.append((f"{strand}{f + 1}", aa.tobytes().decode("ascii")))
    return frames


def trace(query, target):
    r = parasail.sw_trace_striped_16(query, target, GAPO, GAPE, parasail.blosum62)
    tb = r.traceback
    nq = sum(1 for c in tb.query if c != "-")
    qend = r.end_query
    ident = sum(1 for c, q in zip(tb.comp, tb.query) if c == "|" and q != "X")
    return dict(score=r.score, qstart=qend - nq + 1, qend=qend, ident=ident, length=len(tb.comp))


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


def align_record(frames):
    """Return {query: dict} for each focal query whose best local score reaches SCREEN."""
    result = {}
    for label, query in queries.items():
        best = 0
        for _, target in frames:
            best = max(best, parasail.sw_striped_profile_16(profiles[label], target, GAPO, GAPE).score)
        if best < SCREEN:
            continue
        masked, hsps = query, []
        for step in range(MAX_HSP):
            top = None
            for name, target in frames:
                h = trace(masked, target)
                h["frame"] = name
                if top is None or h["score"] > top["score"]:
                    top = h
            if top is None or top["score"] < (SCREEN if step == 0 else MINRAW[label]):
                break
            hsps.append(top)
            first_ok = (top["score"] >= MINRAW[label] and top["ident"] / top["length"] >= 0.25
                        and (top["qend"] - top["qstart"] + 1) / len(query) >= 0.25)
            if step == 0 and not first_ok:
                break
            masked = masked[:top["qstart"]] + "X" * (top["qend"] - top["qstart"] + 1) + masked[top["qend"] + 1:]
        counted = [h for h in hsps if h["score"] >= MINRAW[label]]
        first = hsps[0]
        row = dict(best_score=first["score"], best_identity=first["ident"] / first["length"],
                   best_coverage=(first["qend"] - first["qstart"] + 1) / len(query), best_frame=first["frame"],
                   counted_hsps=len(counted), identity=0.0, coverage=0.0,
                   best_evalue=KK * len(query) * NDB * math.exp(-LAMBDA * first["score"]))
        if counted:
            row["identity"] = sum(h["ident"] for h in counted) / sum(h["length"] for h in counted)
            row["coverage"] = union_length([(h["qstart"], h["qend"]) for h in counted]) / len(query)
        result[label] = row
    return result


rows = []
done = 0
for key in sorted(all_keys):
    seq = sequences.get(key)
    if not seq:
        continue
    frames = [("p", clean_protein(seq))] if key[0] == "protein" else six_frames(seq)
    frames = [f for f in frames if len(f[1]) >= 10]
    if not frames:
        continue
    for label, row in align_record(frames).items():
        rows.append(dict(db=key[0], uid=key[1], acc=meta[key]["acc"], query=label, **row))
    done += 1
    if done % 2000 == 0:
        log("aligned", done, "records,", len(rows), "candidate rows")
log("aligned", done, "records,", len(rows), "candidate rows")

# ---------------------------------------------------------------- 7. gates, decisions, sensitivity
cand = {}
for r in rows:
    cand.setdefault((r["db"], r["uid"]), {})[r["query"]] = r


def created_on_or_before(key, cutoff):
    c = meta[key]["created"]
    return bool(c) and date.fromisoformat(c.replace("/", "-")) <= cutoff


# A2: completeness
a2_windows = all(w["complete"] for w in enumeration)
enumerated = {k for k in members}
missing_meta = sorted(k for k in enumerated if k not in meta)
missing_seq = sorted(k for k in enumerated if k not in sequences)
A2 = a2_windows and not missing_meta and not missing_seq

# A3: date integrity (reported)
late = {}
for focal, cutoff in LIBERAL.items():
    pool = [k for k in enumerated if members[k] <= cutoff and k in meta]
    late[focal] = dict(pool=len(pool), dropped=[meta[k]["acc"] for k in pool if not created_on_or_before(k, cutoff)])

# A1: positive controls
a1 = {}
for focal, cutoff in LIBERAL.items():
    found = {}
    for label in queries:
        found[label] = sorted(meta[k]["acc"] for k in control_ids
                              if k in meta and created_on_or_before(k, cutoff) and label in cand.get(k, {})
                              and cand[k][label]["identity"] >= FOCAL_ID and cand[k][label]["coverage"] >= FOCAL_COV)
    a1[f"{focal}@{cutoff}"] = found
A1 = all(all(v for v in d.values()) for d in a1.values())

# decision
decision, eligible_rows, near = {}, [], {}
for focal, cutoff in LIBERAL.items():
    pool = {k for k in enumerated if members[k] <= cutoff and k in meta and created_on_or_before(k, cutoff)}
    el = []
    for k in pool:
        for label, r in cand.get(k, {}).items():
            if r["identity"] >= MIN_ID and r["coverage"] >= MIN_COV:
                el.append((k, label, r))
    accs = sorted({meta[k]["acc"] for k, _, _ in el})
    decision[focal] = dict(cutoff=cutoff.isoformat(), pool=len(pool), eligible_records=len(accs), accessions=accs,
                           organisms=sorted({meta[k]["organism"] for k, _, _ in el}))
    for k, label, r in el:
        eligible_rows.append(dict(focal=focal, cutoff=cutoff.isoformat(), acc=meta[k]["acc"], organism=meta[k]["organism"],
                                  created=meta[k]["created"], query=label, identity=round(r["identity"], 4),
                                  coverage=round(r["coverage"], 4), title=meta[k]["title"],
                                  created_on_or_before_strict=created_on_or_before(k, STRICT[focal])))
    best = sorted(((r["best_score"], k, label, r) for k in pool for label, r in cand.get(k, {}).items()), reverse=True)[:12]
    near[focal] = [dict(acc=meta[k]["acc"], organism=meta[k]["organism"], created=meta[k]["created"], query=label,
                        best_score=round(s, 1), best_identity=round(r["best_identity"], 3), best_coverage=round(r["best_coverage"], 3),
                        counted_hsps=r["counted_hsps"], identity=round(r["identity"], 3), coverage=round(r["coverage"], 3),
                        title=(meta[k]["title"] or "")[:110]) for s, k, label, r in best]

sensitivity = []
for focal, cutoff in LIBERAL.items():
    pool = {k for k in enumerated if members[k] <= cutoff and k in meta and created_on_or_before(k, cutoff)}
    for theta in THETAS:
        for cover in COVERS:
            accs = {meta[k]["acc"] for k in pool for r in cand.get(k, {}).values() if r["identity"] >= theta and r["coverage"] >= cover}
            sensitivity.append(dict(focal=focal, cutoff=cutoff.isoformat(), identity=theta, coverage=cover, eligible_records=len(accs)))

tier_a_total = sum(d["eligible_records"] for d in decision.values())
outcome = "R3" if not (A1 and A2) else ("R2" if tier_a_total else "R1")


def write_tsv(name, data):
    if not data:
        (OUT / name).write_text("")
        return
    with (OUT / name).open("w", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, list(data[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


write_tsv("enumeration.tsv", enumeration)
write_tsv("records.tsv", [dict(db=k[0], uid=k[1], window_end=members[k].isoformat(), **meta[k], has_sequence=k in sequences)
                          for k in sorted(enumerated) if k in meta])
write_tsv("candidates.tsv", [dict(r, acc=r["acc"], organism=meta[(r["db"], r["uid"])]["organism"],
                                  created=meta[(r["db"], r["uid"])]["created"], title=(meta[(r["db"], r["uid"])]["title"] or "")[:120],
                                  control=(r["db"], r["uid"]) in control_ids, enumerated=(r["db"], r["uid"]) in enumerated)
                             for r in sorted(rows, key=lambda x: -x["best_score"])])
write_tsv("eligible.tsv", eligible_rows)
write_tsv("sensitivity.tsv", sensitivity)
write_tsv("raw_manifest.tsv", manifest)
results = dict(amendment="protocol/stage_decomposition_amendment_1.md", decision_rule_outcome=outcome,
               gates=dict(A1_positive_controls=A1, A1_detail=a1, A2_complete=A2, A2_windows_complete=a2_windows,
                          A2_missing_esummary=len(missing_meta), A2_missing_sequence=len(missing_seq),
                          A2_missing_sequence_examples=[meta[k]["acc"] if k in meta else k[1] for k in missing_seq[:10]]),
               A3_date_integrity={f: dict(pool=v["pool"], dropped=len(v["dropped"]), dropped_accessions=v["dropped"][:20]) for f, v in late.items()},
               thresholds=dict(identity=MIN_ID, coverage=MIN_COV, expect=EXPECT, min_raw_score=MINRAW, screen_raw_score=SCREEN),
               decision_by_focal=decision, near_misses=near, pdat_checks=pdat_checks,
               records=dict(enumerated=len(enumerated), controls=len(control_ids), aligned=done),
               run=dict(python=platform.python_version(), parasail=parasail.__version__, requests=requests.__version__,
                        numpy=np.__version__, runtime_minutes=round((time.time() - START) / 60, 1), tool_name_sent=TOOL))
(OUT / "pool_enumeration_results.json").write_text(json.dumps(results, indent=1), encoding="utf8")
(OUT / "run_log.txt").write_text("\n".join(LOG), encoding="utf8")
log("outcome", outcome, "A1", A1, "A2", A2, "eligible", {f: d["eligible_records"] for f, d in decision.items()})
