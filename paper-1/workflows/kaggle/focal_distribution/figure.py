"""Full distribution of nearest other-species domain distances for the primary rank analysis.

Recomputes the nearest other-species mismatch proportion for every record in the green algal cation
channelrhodopsin group with the same rule as phylogeny.py (L-INS-i alignment, all records, 70% overlap),
then draws the cumulative midrank percentile curve with CrChR1 and CrChR2 marked.
The figure is written only if the recomputed focal distances, tie counts, percentiles and group size
equal the saved focal_ranks.tsv rows. Runs on Kaggle CPU with no internet.
"""
import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

inp, out = Path("/kaggle/input"), Path("/kaggle/working")
if not inp.is_dir() or not out.is_dir():
    raise SystemExit("Run on Kaggle.")

FOCALS = {"CHR00340": "CrChR2", "CHR00351": "CrChR1"}
CUT = 0.7  # primary analysis: minimum jointly observed fraction of the shorter unaligned domain


def source(name):
    hits = sorted(inp.rglob(name))
    if len(hits) != 1:
        raise SystemExit(f"Expected exactly one {name}, found {len(hits)}: {hits}")
    return hits[0]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


registry_path, alignment_path, saved_path = source("registry.tsv"), source("linsi.faa"), source("focal_ranks.tsv")
with registry_path.open() as stream:
    records = {r["source_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
species = {k: tuple(r["species"].split()[:2]) for k, r in records.items()}

data = {}
for section in alignment_path.read_text().split(">")[1:]:
    key, *seq = section.splitlines()
    data[key] = "".join(seq)
if data.keys() != records.keys():
    raise SystemExit("Alignment and registry keys differ")
lengths = {k: len(v.replace("-", "")) for k, v in data.items()}

families = {records[f]["family"] for f in FOCALS}
if len(families) != 1:
    raise SystemExit(f"Focal proteins are in different groups: {families}")
family_name, = families
family = sorted(k for k in data if records[k]["family"] == family_name)

# Same pairwise rule as phylogeny.py: skip same-species pairs, count columns with no gap in either
# sequence, require the overlap fraction, keep each record's minimum distance to another species.
nearest = {}
for i, k in enumerate(family):
    for j in family[:i]:
        if species[k] == species[j]:
            continue
        pairs = [(a, b) for a, b in zip(data[k], data[j]) if "-" not in (a, b)]
        if not pairs:
            continue
        fraction = len(pairs) / min(lengths[k], lengths[j])
        if fraction < CUT:
            continue
        dist = sum(a != b for a, b in pairs) / len(pairs)
        for key in (k, j):
            nearest[key] = min(nearest.get(key, 1.0), dist)

values = list(nearest.values())
n = len(values)


def midrank(d):
    ties = sum(x == d for x in values)
    return 100 * (sum(x < d for x in values) + 0.5 * ties) / n, ties


# Gate: reproduce the saved primary focal rows before drawing anything.
with saved_path.open() as stream:
    saved = list(csv.DictReader(stream, delimiter="\t"))
gate = {}
for fid, label in FOCALS.items():
    primary = [r for r in saved if r["id"] == fid and r["method"] == "linsi"
               and r["sampling"] == "all" and r["min_overlap"] == "0.7"]
    if len(primary) != 1:
        raise SystemExit(f"Expected one saved primary row for {fid}, found {len(primary)}")
    row = primary[0]
    pct, ties = midrank(nearest[fid])
    checks = dict(
        n=(n == int(row["n"])),
        ties=(ties == int(row["ties"])),
        distance=abs(nearest[fid] - float(row["nearest_distance"])) < 1e-12,
        percentile=abs(pct - float(row["percentile"])) < 1e-9,
    )
    gate[label] = dict(recomputed_distance=nearest[fid], recomputed_percentile=pct, ties=ties, checks=checks)
    if not all(checks.values()):
        raise SystemExit(f"Gate failed for {label}: {gate[label]} vs saved {row}")

# Range of the focal percentile across alignment, overlap and sampling settings (saved table, 8 rows each).
ranges = {}
for fid, label in FOCALS.items():
    pcts = [float(r["percentile"]) for r in saved if r["id"] == fid]
    ranges[label] = (min(pcts), max(pcts), len(pcts))

# Machine-readable per-record table.
ordered = sorted(nearest, key=lambda k: (nearest[k], k))
with (out / "all_record_nearest_distance.tsv").open("w", newline="") as stream:
    writer = csv.writer(stream, delimiter="\t")
    writer.writerow(["source_id", "species", "group", "nearest_distance", "ties_at_value", "midrank_percentile", "focal"])
    for k in ordered:
        pct, ties = midrank(nearest[k])
        writer.writerow([k, " ".join(species[k]), family_name, repr(nearest[k]), ties, repr(pct), FOCALS.get(k, "")])

# Figure.
INK, MUTED, GRID, FOCAL_COLOR = "#222222", "#6b6b6b", "#d9d9d9", "#235e72"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["font.size"] = 9
fig, ax = plt.subplots(figsize=(6.6, 3.7), layout="constrained")
xmax = max(values) * 1.04
unique = sorted(set(values))
ax.plot(unique, [midrank(d)[0] for d in unique], color=MUTED, lw=1.4, drawstyle="default", zorder=2)
ax.vlines(values, 0, 3.2, color=MUTED, lw=0.5, alpha=0.7, zorder=1)  # rug: one tick per record
ax.axhline(50, color=GRID, ls=":", lw=1, zorder=0)
ax.text(xmax, 51, "median", ha="right", va="bottom", color=MUTED, fontsize=8)

offsets = {"CrChR1": (-10, 12, "right", "bottom"), "CrChR2": (10, -14, "left", "top")}
for fid, label in FOCALS.items():
    d = nearest[fid]
    pct = gate[label]["recomputed_percentile"]
    # The sensitivity range of each focal percentile (about 2 points) is narrower than the marker, so it is
    # reported in the caption and in figure_receipt.json rather than drawn.
    ax.plot(d, pct, "o", color=FOCAL_COLOR, mec="white", mew=1.5, ms=8, zorder=4)
    dx, dy, ha, va = offsets[label]
    ax.annotate(f"{label}\nmismatch {d:.3f}, percentile {pct:.1f}", (d, pct), xytext=(dx, dy),
                textcoords="offset points", ha=ha, va=va, multialignment="left", color=INK, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6, shrinkA=0, shrinkB=5))

ax.set(xlim=(min(values) - 0.01, xmax), ylim=(0, 100),
       xlabel="Nearest other-species mismatch proportion (aligned rhodopsin domain)",
       ylabel=f"Midrank percentile within {n} records")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(length=3)
fig.savefig(out / "focal_distribution.pdf")
fig.savefig(out / "focal_distribution.png", dpi=200)

receipt = dict(
    script="figure.py", group=family_name, records_in_group=len(family), records_with_estimate=n,
    min_overlap=CUT, alignment="linsi", sampling="all",
    inputs={p.name: sha(p) for p in (registry_path, alignment_path, saved_path)},
    gate=gate, focal_percentile_ranges={k: dict(min=v[0], max=v[1], rows=v[2]) for k, v in ranges.items()},
    distance_summary=dict(min=min(values), median=sorted(values)[n // 2], max=max(values)),
    python=platform.python_version(), matplotlib=matplotlib.__version__,
)
(out / "figure_receipt.json").write_text(json.dumps(receipt, indent=2))
print(json.dumps(receipt, indent=2))
