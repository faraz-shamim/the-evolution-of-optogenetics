"""Measure catalogue structure and evidence availability on a Kaggle CPU."""
import csv
import hashlib
import json
import platform
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import openpyxl
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path("/kaggle/working")
if not ROOT.is_dir() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run this experiment on Kaggle.")

RAW = ROOT / "raw"
RAW.mkdir(exist_ok=True)
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(
    total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504)
)))
manifest = []
files = {
    "Channelrhodopsins_Updated_List.xlsx": "d94c48036b49f186ef06f56f11033672",
    "Channelrhodopsins_Original_List.xlsx": "ec7be398f0ca65910ccb867b7d4e8382",
}
for name, md5 in files.items():
    url = f"https://zenodo.org/records/15044377/files/{name}?download=1"
    target = RAW / name
    if target.exists():
        body = target.read_bytes()
    else:
        reply = session.get(url, timeout=(15, 90))
        reply.raise_for_status()
        body = reply.content
    if hashlib.md5(body).hexdigest() != md5:
        raise ValueError(f"Publisher checksum mismatch for {name}")
    if not target.exists():
        target.write_bytes(body)
    manifest.append(dict(record="10.5281/zenodo.15044377", version="2.0", url=url,
                         file=name, sha256=hashlib.sha256(body).hexdigest(), bytes=len(body),
                         verified_utc=datetime.now(timezone.utc).isoformat()))

def write_tsv(name, rows):
    with (ROOT / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

write_tsv("manifest.tsv", manifest)
inventory = []
fields = []
groups = Counter()
for name in files:
    book = openpyxl.load_workbook(RAW / name, read_only=True, data_only=True)
    for sheet in book:
        records = sheet.values
        for header in records:
            if any(str(value).strip().lower() == "sequence" for value in header):
                break
        else:
            inventory.append(dict(file=name, sheet=sheet.title, sequence_rows=0, status="no sequence header"))
            continue
        columns = [str(value or "").strip() for value in header]
        seq_index = next(i for i, value in enumerate(columns) if value.lower() == "sequence")
        counts = [0] * len(columns)
        total = 0
        for row in records:
            if len(row) <= seq_index or not row[seq_index]:
                continue
            total += 1
            for i, value in enumerate(row[:len(columns)]):
                counts[i] += value is not None and str(value).strip() != ""
            if name.startswith("Channelrhodopsins_Updated"):
                record = dict(zip((c.casefold() for c in columns), row))
                groups[sheet.title, str(record.get("taxonomic group") or "unspecified")] += 1
        inventory.append(dict(file=name, sheet=sheet.title, sequence_rows=total, status="parsed"))
        fields.extend(dict(file=name, sheet=sheet.title, column=col, populated=n, sequence_rows=total)
                      for col, n in zip(columns, counts) if col)
    book.close()
write_tsv("sheet_inventory.tsv", inventory)
if not all(any(r["file"] == name and r["sequence_rows"] > 0 for r in inventory) for name in files):
    raise ValueError(f"Unrecognised workbook schema: {inventory}")
write_tsv("field_coverage.tsv", fields)
write_tsv("taxonomic_inventory.tsv", [dict(sheet=s, source_taxonomic_group=g, rows=n)
          for (s, g), n in sorted(groups.items())])
(ROOT / "runtime.json").write_text(json.dumps(dict(python=sys.version, os=platform.platform(),
    openpyxl=openpyxl.__version__, requests=requests.__version__), indent=2))
