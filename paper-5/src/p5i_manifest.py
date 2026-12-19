"""Pinned list of the archive assets used (137 extracellular NWB files, DANDI:000009 version 0.220126.1903) and its verification.
  verify (default):  python -I src/p5i_manifest.py verify <raw_dir>
      re-hashes the local files (found as <raw_dir>/<subject folder>/<file>.nwb, the layout of the archive) and compares them with the pinned list
      results/data_manifest/nwb_assets_manifest.tsv; writes results/data_manifest/nwb_verify.tsv; exit code 1 if a file is missing or differs.
  create:            python -I src/p5i_manifest.py create <download_table.tsv> <raw_dir>
      builds the pinned list from a download table with columns file, asset_id, url, sha256, api_sha256 (needs results/pairs/trials_status.tsv.gz for the cohort flag).
The NWB files are read as bytes only (hashing); nothing is executed or parsed here."""
import os, sys, glob, hashlib, datetime as dt
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.abspath(os.path.join(HERE, ".."))
D = os.path.join(P, "results", "data_manifest"); PIN = os.path.join(D, "nwb_assets_manifest.tsv")
def locate(raw_dir, base):
    hits = glob.glob(os.path.join(raw_dir, "*", base))
    return hits[0] if hits else None
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""): h.update(chunk)
    return h.hexdigest()
mode = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ("verify", "create") else "verify"
args = sys.argv[2:] if len(sys.argv) > 1 and sys.argv[1] in ("verify", "create") else sys.argv[1:]
os.makedirs(D, exist_ok=True)
if mode == "create":
    man_path, raw_dir = args[0], args[1]
    m = pd.read_csv(man_path, sep="\t")
    coh = set(pd.read_csv(os.path.join(P, "results", "pairs", "trials_status.tsv.gz"), sep="\t", usecols=["session"]).session.unique())
    rows = []
    for r in m.itertuples():
        base = os.path.basename(r.file); path = locate(raw_dir, base)
        if path is None: print("MISSING", base); sys.exit(1)
        hx = sha256(path)
        rows.append(dict(file=base, asset_id=r.asset_id, url=r.url, bytes=os.path.getsize(path), sha256_recomputed=hx, sha256_at_download=r.sha256, archive_digest=r.api_sha256,
                         recomputed_equals_archive=bool(hx == r.api_sha256), recomputed_equals_download=bool(hx == r.sha256), in_primary_cohort=bool(base[:-4] in coh)))
    out = pd.DataFrame(rows); out.to_csv(PIN, sep="\t", index=False)
    print(len(out), "files pinned;", int(out.recomputed_equals_archive.sum()), "match the archive digest")
    sys.exit(0)
raw_dir = args[0] if args else os.environ.get("P5I_RAW", "")
if not os.path.exists(PIN): print("pinned list missing:", PIN); sys.exit(2)
if not raw_dir or not os.path.isdir(raw_dir): print("ERROR: raw data directory not found (give it as the argument or set P5I_RAW):", repr(raw_dir)); sys.exit(2)
pin = pd.read_csv(PIN, sep="\t"); rows = []; bad = 0
for r in pin.itertuples():
    path = locate(raw_dir, r.file)
    if path is None: rows.append(dict(file=r.file, found=False, bytes=None, sha256_recomputed=None, matches_pinned=False)); bad += 1; continue
    hx = sha256(path); ok = bool(hx == r.sha256_recomputed and os.path.getsize(path) == r.bytes and (pd.isna(r.archive_digest) or hx == r.archive_digest))
    bad += (not ok); rows.append(dict(file=r.file, found=True, bytes=os.path.getsize(path), sha256_recomputed=hx, matches_pinned=ok))
v = pd.DataFrame(rows); v.to_csv(os.path.join(D, "nwb_verify.tsv"), sep="\t", index=False)
print(len(v), "files checked;", int(v.matches_pinned.sum()), "match the pinned list;", bad, "missing or different;", dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"))
sys.exit(1 if bad else 0)
