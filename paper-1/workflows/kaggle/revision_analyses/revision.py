"""Revision analyses added after the first manuscript draft. All are post hoc and are labelled so in the paper.

1. Taxon-sampling sensitivity: how the focal midrank percentiles change when a random subset of species is
   removed from the green algal cation channelrhodopsin group (the focal species is always retained).
2. Concordance between the 2014 discovery-figure assay marks and the 2021 testing flags for the numbered
   chlorophytes in the 2014 screen.
3. Redundancy summary of the nearest other-species distances (records with an identical-domain relative in
   another species).

Every analysis starts from saved outputs of earlier Kaggle kernels. The script stops unless the recomputed
full-sample distances equal the saved per-record table, so a retention fraction of 1.0 reproduces the
primary analysis exactly. Runs on Kaggle CPU with no internet.
"""
import csv
import hashlib
import json
import platform
import random
from collections import Counter
from pathlib import Path

inp, out = Path("/kaggle/input"), Path("/kaggle/working")
if not inp.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

SEED = 20261208
REPLICATES = 5000
LEVELS = (0.9, 0.75, 0.5)  # fraction of species retained
CUT = 0.7
FOCALS = {"CHR00340": "CrChR2", "CHR00351": "CrChR1"}
EXPECTED_2014_SHA = "8e63a075e99245157dc1f7b7aab35ebb2a34034b9fd268711ac366ea3c415b5c"


def source(name):
    hits = sorted(inp.rglob(name))
    if len(hits) != 1:
        raise SystemExit(f"Expected exactly one {name}, found {len(hits)}: {hits}")
    return hits[0]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def quantile(sorted_values, p):
    pos = p * (len(sorted_values) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_values) - 1)
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (pos - lo)


registry_path, alignment_path = source("registry.tsv"), source("linsi.faa")
saved_path, screen_path = source("all_record_nearest_distance.tsv"), source("2014_screen.tsv")
if sha(screen_path) != EXPECTED_2014_SHA:
    raise SystemExit("2014_screen.tsv differs from the table used in the manuscript")

records = {r["source_id"]: r for r in tsv(registry_path)}
species = {k: tuple(r["species"].split()[:2]) for k, r in records.items()}
data = {}
for section in alignment_path.read_text().split(">")[1:]:
    key, *seq = section.splitlines()
    data[key] = "".join(seq)
if data.keys() != records.keys():
    raise SystemExit("Alignment and registry keys differ")
lengths = {k: len(v.replace("-", "")) for k, v in data.items()}
family_name, = {records[f]["family"] for f in FOCALS}
family = sorted(k for k in data if records[k]["family"] == family_name)
if len({species[f] for f in FOCALS}) != 1:
    raise SystemExit("Focal proteins are not from one species")
focal_species = species["CHR00340"]

# Pairwise neighbours under the primary rule, sorted by distance.
neighbours = {k: [] for k in family}
for i, k in enumerate(family):
    for j in family[:i]:
        if species[k] == species[j]:
            continue
        pairs = [(a, b) for a, b in zip(data[k], data[j]) if "-" not in (a, b)]
        if not pairs or len(pairs) / min(lengths[k], lengths[j]) < CUT:
            continue
        dist = sum(a != b for a, b in pairs) / len(pairs)
        neighbours[k].append((dist, j))
        neighbours[j].append((dist, k))
for k in neighbours:
    neighbours[k].sort()


def nearest_for(retained_species):
    table = {}
    for k in family:
        if species[k] not in retained_species:
            continue
        for dist, other in neighbours[k]:
            if species[other] in retained_species:
                table[k] = dist
                break
    return table


def midrank(table, key):
    values = list(table.values())
    d = table[key]
    ties = sum(x == d for x in values)
    return 100 * (sum(x < d for x in values) + 0.5 * ties) / len(values)


# Gate: the full sample must reproduce the saved per-record table.
all_species = sorted({species[k] for k in family})
full = nearest_for(set(all_species))
saved = {r["source_id"]: r for r in tsv(saved_path)}
if full.keys() != saved.keys():
    raise SystemExit("Record sets differ from the saved per-record table")
for k, d in full.items():
    if abs(d - float(saved[k]["nearest_distance"])) > 1e-12:
        raise SystemExit(f"Distance mismatch for {k}")
for fid in FOCALS:
    if abs(midrank(full, fid) - float(saved[fid]["midrank_percentile"])) > 1e-9:
        raise SystemExit(f"Percentile mismatch for {fid}")

# 1. Taxon-sampling sensitivity.
rng = random.Random(SEED)
others = [s for s in all_species if s != focal_species]
replicate_rows, summary = [], {}
for level in LEVELS:
    keep_total = round(level * len(all_species))
    draws = {label: [] for label in FOCALS.values()}
    for rep in range(REPLICATES):
        retained = set(rng.sample(others, keep_total - 1)) | {focal_species}
        table = nearest_for(retained)
        row = dict(level=level, replicate=rep, species_retained=len(retained), records_with_estimate=len(table))
        for fid, label in FOCALS.items():
            if fid not in table:
                raise SystemExit(f"{label} has no estimate in replicate {rep} at level {level}")
            row[label] = midrank(table, fid)
            draws[label].append(row[label])
        replicate_rows.append(row)
    summary[str(level)] = {}
    for label, values in draws.items():
        ordered = sorted(values)
        summary[str(level)][label] = dict(
            species_retained=keep_total, replicates=REPLICATES,
            median=quantile(ordered, 0.5), p2_5=quantile(ordered, 0.025), p97_5=quantile(ordered, 0.975),
            min=ordered[0], max=ordered[-1],
            share_within_25_75=sum(25 <= v <= 75 for v in values) / len(values),
        )
with (out / "taxon_subsampling_replicates.tsv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(replicate_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(replicate_rows)

# 2. Concordance of the 2014 figure marks with the 2021 testing flags.
screen = tsv(screen_path)
chlorophytes = [r for r in screen if r["chlorophyte"] == "True"]
matched = [r for r in chlorophytes if r["later_S1_rows"].strip()]
unmatched = [r for r in chlorophytes if not r["later_S1_rows"].strip()]
concordance = dict(
    numbered_entries=len(screen),
    numbered_chlorophytes=len(chlorophytes),
    figure_status_chlorophytes=dict(Counter(r["figure_status"] for r in chlorophytes)),
    matched_to_2021_row=len(matched),
    without_2021_row=dict(total=len(unmatched), by_figure_status=dict(Counter(r["figure_status"] for r in unmatched))),
    crosstab_matched=[dict(figure_status=s, tested_flag_2021=t, n=n)
                      for (s, t), n in sorted(Counter((r["figure_status"], r["later_S1_tested"]) for r in matched).items())],
    input_sha256=sha(screen_path),
)

# 3. Redundancy summary.
distances = sorted(full.values())
redundancy = dict(
    records=len(distances), species=len(all_species),
    records_with_identical_domain_in_other_species=sum(d == 0 for d in distances),
    distance_quantiles={str(p): quantile(distances, p) for p in (0.05, 0.25, 0.5, 0.75, 0.95)},
)

result = dict(
    group=family_name, seed=SEED, replicates_per_level=REPLICATES, retention_levels=list(LEVELS),
    min_overlap=CUT, alignment="linsi", focal_species=" ".join(focal_species),
    focal_full_sample={label: midrank(full, fid) for fid, label in FOCALS.items()},
    taxon_subsampling=summary, concordance_2014_2021=concordance, redundancy=redundancy,
    inputs={p.name: sha(p) for p in (registry_path, alignment_path, saved_path, screen_path)},
    python=platform.python_version(),
)
(out / "revision_results.json").write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
