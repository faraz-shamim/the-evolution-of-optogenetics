#!/usr/bin/env python
"""Result registry: every manuscript number is traced to a saved machine-readable output.

Registry file per paper: papers/<p>/results/result_registry.tsv, columns
  claim_id, estimand, dataset_version, script, run_id, output_file, output_field, fmt, n, manuscript_location,
  output_sha256_at_registration, registered_utc
  - output_file: path relative to the paper dir (JSON or TSV/CSV)
  - output_field: for JSON a dotted path (e.g. "primary.estimate" or "ci.0"); for TSV "ROW_SELECT:COLUMN" where
    ROW_SELECT is `col=value` (exactly one row must match), e.g. "construct=ChR2:ratio"
  - fmt: python format spec applied to the value ("{:.2f}", "{:d}", "{}")

Commands
  add     register a claim (computes output sha256 now)
  emit    resolve all claims and write manuscript/numbers.tex with \\newcommand{\\Num<ClaimId>}{value}
  check   (a) recompute output hashes -> STALE if an output changed since registration (re-register after rerun),
          (b) every \\Num macro used in the .tex files exists in numbers.tex, (c) every defined macro is used or flagged

Usage: _env/core/Scripts/python.exe -I shared/methods/result_registry.py <cmd> --paper-dir papers/paper04_optical_thermal ...
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import pathlib
import re
import sys

COLS = ["claim_id", "estimand", "dataset_version", "script", "run_id", "output_file", "output_field", "fmt", "n",
        "manuscript_location", "output_sha256_at_registration", "registered_utc"]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def reg_path(paper: pathlib.Path) -> pathlib.Path:
    return paper / "results" / "result_registry.tsv"


def load(paper: pathlib.Path) -> list[dict]:
    f = reg_path(paper)
    if not f.exists():
        return []
    with open(f, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def save(paper: pathlib.Path, rows: list[dict]) -> None:
    f = reg_path(paper)
    f.parent.mkdir(parents=True, exist_ok=True)
    with open(f, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})


def resolve(paper: pathlib.Path, row: dict):
    f = paper / row["output_file"]
    if f.suffix.lower() == ".json":
        v = json.loads(f.read_text(encoding="utf-8"))
        for part in row["output_field"].split("."):
            v = v[int(part)] if isinstance(v, list) else v[part]
        return v
    delim = "\t" if f.suffix.lower() in {".tsv", ".txt"} else ","
    sel, col = row["output_field"].rsplit(":", 1)
    k, val = sel.split("=", 1)
    with open(f, encoding="utf-8", newline="") as fh:
        hits = [r for r in csv.DictReader(fh, delimiter=delim) if r.get(k) == val]
    if len(hits) != 1:
        raise ValueError(f"{row['claim_id']}: selector {sel!r} matched {len(hits)} rows (need exactly 1)")
    x = hits[0][col]
    try:
        return int(x) if re.fullmatch(r"-?\d+", x) else float(x)
    except ValueError:
        return x


def macro_name(claim_id: str) -> str:
    return "Num" + re.sub(r"[^A-Za-z]", "", claim_id.title().replace("_", "")) + "".join(
        {"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five", "6": "Six", "7": "Seven",
         "8": "Eight", "9": "Nine"}[c] for c in claim_id if c.isdigit())


def cmd_add(a) -> int:
    paper = pathlib.Path(a.paper_dir).resolve()
    rows = [r for r in load(paper) if r["claim_id"] != a.claim_id]
    out = paper / a.output_file
    if not out.exists():
        print(f"output file missing: {out}", file=sys.stderr)
        return 2
    rows.append({"claim_id": a.claim_id, "estimand": a.estimand, "dataset_version": a.dataset_version, "script": a.script,
                 "run_id": a.run_id, "output_file": a.output_file, "output_field": a.output_field, "fmt": a.fmt, "n": a.n,
                 "manuscript_location": a.location, "output_sha256_at_registration": sha256_file(out),
                 "registered_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")})
    save(paper, rows)
    print(f"registered {a.claim_id}")
    return 0


def cmd_emit(a) -> int:
    paper = pathlib.Path(a.paper_dir).resolve()
    lines = ["% AUTO-GENERATED from results/result_registry.tsv by result_registry.py emit. Do not edit by hand."]
    seen = {}
    for r in load(paper):
        val = resolve(paper, r)
        txt = r["fmt"].format(val) if r["fmt"] else str(val)
        m = macro_name(r["claim_id"])
        if m in seen:
            print(f"macro name collision {m}: {seen[m]} vs {r['claim_id']}", file=sys.stderr)
            return 2
        seen[m] = r["claim_id"]
        lines.append(f"\\newcommand{{\\{m}}}{{{txt}}}  % {r['claim_id']} <- {r['output_file']}::{r['output_field']} (run {r['run_id']})")
    out = paper / "manuscript" / "numbers.tex"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {out} ({len(seen)} macros)")
    return 0


def cmd_check(a) -> int:
    paper = pathlib.Path(a.paper_dir).resolve()
    problems = 0
    rows = load(paper)
    for r in rows:
        f = paper / r["output_file"]
        if not f.exists():
            print(f"MISSING output for {r['claim_id']}: {r['output_file']}")
            problems += 1
        elif sha256_file(f) != r["output_sha256_at_registration"]:
            print(f"STALE {r['claim_id']}: {r['output_file']} changed since registration; rerun consumers and re-register")
            problems += 1
    defined = set()
    nt = paper / "manuscript" / "numbers.tex"
    if nt.exists():
        defined = set(re.findall(r"\\newcommand\{\\(Num[A-Za-z]+)\}", nt.read_text(encoding="utf-8")))
    used = set()
    for t in (paper / "manuscript").glob("*.tex"):
        if t.name == "numbers.tex":
            continue
        used |= set(re.findall(r"\\(Num[A-Za-z]+)\b", t.read_text(encoding="utf-8")))
    for u in sorted(used - defined):
        print(f"UNDEFINED macro used in manuscript: \\{u}")
        problems += 1
    for d in sorted(defined - used):
        print(f"note: macro defined but unused: \\{d}")
    print(f"{len(rows)} registered claims; {problems} problems")
    return 1 if problems else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("add")
    a.add_argument("--paper-dir", required=True)
    for k in ("claim-id", "estimand", "dataset-version", "script", "run-id", "output-file", "output-field", "location"):
        a.add_argument(f"--{k}", required=True)
    a.add_argument("--fmt", default="{}")
    a.add_argument("--n", default="")
    a.set_defaults(fn=cmd_add)
    e = sub.add_parser("emit")
    e.add_argument("--paper-dir", required=True)
    e.set_defaults(fn=cmd_emit)
    c = sub.add_parser("check")
    c.add_argument("--paper-dir", required=True)
    c.set_defaults(fn=cmd_check)
    args = ap.parse_args()
    return args.fn(args)


if __name__ == "__main__":
    raise SystemExit(main())
