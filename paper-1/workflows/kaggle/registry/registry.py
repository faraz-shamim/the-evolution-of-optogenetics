"""Build a source-labelled Chlorophyta registry and verify focal domain positions."""
import csv
import hashlib
import json
import re
from pathlib import Path

import requests
from openpyxl import load_workbook
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

root = Path("/kaggle/working")
inputs = Path("/kaggle/input")
if not root.is_dir() or not inputs.is_dir():
    raise SystemExit("Run on Kaggle.")
book_path, = inputs.rglob("Channelrhodopsins_Updated_List.xlsx")
if hashlib.sha256(book_path.read_bytes()).hexdigest() != "fe45e34b2398b93ea8c4686bf274a960c20c7c8c945c2e188ba4ca06d8b34c85":
    raise ValueError("Unexpected catalogue version")

def save(name, rows, fields):
    with (root / name).open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(total=3, backoff_factor=1,
              status_forcelist=(429, 500, 502, 503, 504))))
refs = {}
for acc in ["Q8RUT8", "Q93WP2", "Q8L435"]:
    r = session.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=(8, 25))
    r.raise_for_status()
    source = r.json()
    if source["primaryAccession"] != acc or source["organism"]["taxonId"] != 3055:
        raise ValueError(f"Reference changed: {acc}")
    (root / f"{acc}.json").write_bytes(r.content)
    refs[acc] = source["sequence"]["value"]

book = load_workbook(book_path, read_only=True, data_only=True)
registry, excluded, mappings = [], [], []
fasta, full_fasta = [], []
for sheet in book:
    values = sheet.values
    for header in values:
        if "Sequence" in header:
            break
    else:
        raise ValueError("Missing sequence column")
    for row in values:
        rec = dict(zip(header, row))
        if not rec.get("Sequence"):
            continue
        key = f"zenodo15044377:{sheet.title}:{rec['ID']}"
        group = str(rec.get("Taxonomic group") or "")
        species = str(rec.get("Species") or "").strip()
        domain = "".join(str(rec.get("Rhodopsin domain sequence") or "").split()).upper()
        full = "".join(str(rec["Sequence"]).split()).upper()
        reason = ""
        if sheet.title != "full_channelrhodopsins":
            reason = sheet.title
        elif group != "Viridiplantae: Chlorophyta":
            reason = "outside Chlorophyta or unresolved"
        elif not re.match(r"^[A-Z][a-z-]+ [a-z][a-z-]+(?:\s|$)", species) or re.search(r"\b(sp|cf|aff)\b", species):
            reason = "species binomial unresolved"
        elif not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", domain) or domain not in full:
            reason = "ambiguous domain or mapping to parent failed"
        entry = dict(id=key, source_id=rec["ID"], version=rec.get("Sequence version"),
                     sequence_name=rec["Sequence name"], species=species, source_group=group,
                     family=rec.get("ChR group"), symbol=rec.get("Symbol"), sheet=sheet.title)
        if reason:
            excluded.append(dict(entry, reason=reason))
            continue
        entry.update(domain_length=len(domain), full_length=len(full), first_mention=rec.get("First mention"),
                     constructs=rec.get("Constructs"), currents=rec.get("Currents"),
                     currents_reference=rec.get("Currents reference"), domain_sha256=hashlib.sha256(domain.encode()).hexdigest())
        registry.append(entry)
        fasta.append(f">{key}\n{domain}\n")
        full_fasta.append(f">{key}\n{full}\n")
        if species.startswith("Chlamydomonas reinhardtii"):
            for acc, sequence in refs.items():
                pos = sequence.find(domain)
                if pos >= 0 and sequence.count(domain) == 1:
                    mappings.append(dict(id=key, accession=acc, domain_start_1based=pos+1,
                                         domain_end_inclusive=pos+len(domain), exact_full_length=(full==sequence)))
if not registry or len({r["id"] for r in registry}) != len(registry):
    raise ValueError("Registry is empty or contains duplicate identifiers")
save("registry.tsv", registry, list(registry[0]))
save("excluded.tsv", excluded, list(excluded[0]))
save("focal_reference_matches.tsv", mappings, ["id","accession","domain_start_1based","domain_end_inclusive","exact_full_length"])
(root / "domains.fasta").write_text("".join(fasta))
(root / "channelrhodopsins.fasta").write_text("".join(full_fasta))
(root / "counts.json").write_text(json.dumps(dict(included=len(registry),excluded=len(excluded),
    source_sheet_rows=len(registry)+len(excluded),reference_matches=len(mappings)),indent=2))
