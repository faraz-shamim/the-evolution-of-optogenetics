"""Selectivity paper, step 2: label-blind alignment, lineage assignment, identity matrices, duplicate groups.

Protocol: protocol/selectivity_transfer.md (frozen 2026-12-15). Reads no selectivity label. Kaggle only.
"""
import csv, hashlib, json, re, shutil, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, openpyxl, requests

ROOT = Path("/kaggle/working")
if not ROOT.is_dir() or not Path("/kaggle/input").is_dir():
    raise SystemExit("Run this experiment on Kaggle.")
S = requests.Session(); S.headers["User-Agent"] = "channelrhodopsin-alignment/1.0"
NAME, MD5 = "Channelrhodopsins_Updated_List.xlsx", "d94c48036b49f186ef06f56f11033672"
body = S.get(f"https://zenodo.org/records/15044377/files/{NAME}?download=1", timeout=(15, 120)).content
assert hashlib.md5(body).hexdigest() == MD5
(ROOT / NAME).write_bytes(body)
wb = openpyxl.load_workbook(ROOT / NAME, read_only=True, data_only=True)
rows = list(wb["full_channelrhodopsins"].values)
head = [str(x).strip() if x else "" for x in rows[0]]; ix = {n: i for i, n in enumerate(head) if n}
data = [r for r in rows[1:] if r[ix["ID"]]]
assert len(data) == 639
ids = [r[ix["ID"]] for r in data]
dom = {r[ix["ID"]]: re.sub(r"\s", "", str(r[ix["Rhodopsin domain sequence"]])).upper() for r in data}
full = {r[ix["ID"]]: re.sub(r"\s", "", str(r[ix["Sequence"]])).upper() for r in data}
assert all(re.fullmatch(r"[A-Z]+", s) for s in dom.values())

# ---- lineage (label-blind) ----
TOP = ["Viridiplantae", "Cryptista", "Stramenopiles", "Alveolata", "Haptophyta", "Ancyromonadida", "Giant viruses", "Opisthokonta", "Fungi", "Provora"]
def from_ncbi(lineage):
    for key, top in [("Viridiplantae", "Viridiplantae"), ("Cryptophyceae", "Cryptista"), ("Cryptista", "Cryptista"), ("Stramenopiles", "Stramenopiles"),
                     ("Alveolata", "Alveolata"), ("Haptophyta", "Haptophyta"), ("Ancyromonadida", "Ancyromonadida"), ("Provora", "Provora"),
                     ("Fungi", "Fungi"), ("Viruses", "Giant viruses"), ("Opisthokonta", "Opisthokonta")]:
        if key in lineage: return top
    return None
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
def tax_lineage(name):
    cleaned = re.sub(r"\b(strain|isolate|CCMP\S*|CCAC\S*|SAG\s*\S*|CCAP\S*|RHODO|Caron Lab Isolate)\b.*$", "", name).strip()
    tries = [cleaned, " ".join(cleaned.split()[:2]), cleaned.split()[0] if cleaned else ""]
    for t in dict.fromkeys(x for x in tries if x):
        r = S.get(f"{EU}/esearch.fcgi", params=dict(db="taxonomy", term=t, retmode="json", tool="chr-lineage"), timeout=60).json()
        time.sleep(0.4)
        idl = r.get("esearchresult", {}).get("idlist", [])
        if idl:
            x = S.get(f"{EU}/efetch.fcgi", params=dict(db="taxonomy", id=idl[0], retmode="xml", tool="chr-lineage"), timeout=60).text
            time.sleep(0.4)
            m = re.search(r"<Lineage>(.*?)</Lineage>", x)
            if m: return t, m.group(1)
    return None, None
lin = []
for r in data:
    tg = str(r[ix["Taxonomic group"]] or "").strip()
    sp = str(r[ix["Species"]] or "").strip()
    if tg:
        top = tg.split(":")[0].strip(); src = "catalogue"; q = ""; ncbi = ""
        if top not in TOP: top = "unmapped:" + top
    else:
        q, ncbi = tax_lineage(sp) if sp else (None, None)
        top = from_ncbi(ncbi or "") or "unassigned"; src = "ncbi_taxonomy" if ncbi else "unresolved"
    lin.append(dict(id=r[ix["ID"]], species=sp, catalogue_taxonomic_group=tg, lineage=top, lineage_source=src, ncbi_query=q or "", ncbi_lineage=(ncbi or "")[:300]))
def tsv(name, rows):
    with (ROOT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
tsv("lineage.tsv", lin)

# ---- alignment ----
if not shutil.which("mafft"):
    subprocess.run(["apt-get", "-o", "Acquire::Retries=2", "update", "-qq"], check=True)
    subprocess.run(["apt-get", "install", "--no-install-recommends", "-y", "mafft"], check=True)
inp = ROOT / "domains.faa"
inp.write_text("".join(f">{k}\n{dom[k]}\n" for k in ids))
mver = subprocess.run(["mafft", "--version"], capture_output=True, text=True).stderr.strip()
def fasta(p):
    d = {}
    for part in p.read_text().split(">")[1:]:
        t, *s = part.splitlines(); d[t.strip()] = "".join(s).upper()
    return d
aln = {}
for label, opts in [("linsi", ["--localpair", "--maxiterate", "1000"]), ("auto", ["--auto"])]:
    out = ROOT / f"{label}.faa"
    with out.open("w") as f, (ROOT / f"{label}.log").open("w") as lg:
        subprocess.run(["mafft", "--thread", "4", "--amino", *opts, str(inp)], stdout=f, stderr=lg, check=True)
    a = fasta(out)
    assert list(a) == ids and all(a[k].replace("-", "") == dom[k] for k in ids), "round trip failed"
    assert len({len(v) for v in a.values()}) == 1
    aln[label] = a

# ---- identity matrices ----
AA = "ACDEFGHIKLMNPQRSTVWYXBZUO"
def identity(a):
    L = len(next(iter(a.values())))
    arr = np.array([[ord(c) for c in a[k]] for k in ids], dtype=np.int16)
    nong = (arr != ord("-")).astype(np.float32)
    match = np.zeros((len(ids), len(ids)), dtype=np.float32)
    for c in AA:
        m = (arr == ord(c)).astype(np.float32); match += m @ m.T
    both = nong @ nong.T
    ln = nong.sum(1)
    minlen = np.minimum.outer(ln, ln)
    with np.errstate(divide="ignore", invalid="ignore"):
        idm = match / both
        ok = both / minlen >= 0.70
    idm = np.where(ok & (both > 0), idm, np.nan)
    np.fill_diagonal(idm, 1.0)
    return idm.astype(np.float32), L
meta = {}
for label in aln:
    idm, L = identity(aln[label])
    np.savez_compressed(ROOT / f"identity_{label}.npz", ids=np.array(ids), identity=idm)
    meta[label] = dict(columns=L, sha256=hashlib.sha256((ROOT / f"{label}.faa").read_bytes()).hexdigest(),
                       median_identity=float(np.nanmedian(idm[np.triu_indices(len(ids), 1)])),
                       undefined_pairs=int(np.isnan(idm[np.triu_indices(len(ids), 1)]).sum()))

# ---- duplicate groups (union-find on identity thresholds, linsi alignment) ----
idm = np.load(ROOT / "identity_linsi.npz")["identity"]
def groups(th):
    par = list(range(len(ids)))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    ii, jj = np.where(np.nan_to_num(idm, nan=0) >= th)
    for i, j in zip(ii, jj):
        if i < j: par[f(i)] = f(j)
    return [f(i) for i in range(len(ids))]
g = {th: groups(th) for th in (0.99, 0.95, 0.90)}
exact = {}
for k in ids: exact.setdefault(dom[k], len(exact))
tsv("duplicate_groups.tsv", [dict(id=k, exact_domain_group=exact[dom[k]], group99=g[0.99][i], group95=g[0.95][i], group90=g[0.90][i]) for i, k in enumerate(ids)])
# label-blind sequence clusters, single linkage at 40 percent
c40 = groups(0.40)
tsv("clusters_40.tsv", [dict(id=k, cluster40=c40[i]) for i, k in enumerate(ids)])

# ---- reference numbering (UniProt Q8RUT8 = CrChR2) and gate G3 ----
ref = S.get("https://rest.uniprot.org/uniprotkb/Q8RUT8.fasta", timeout=60).text
refseq = "".join(ref.splitlines()[1:]).upper()
cr2 = next(k for k in ids if full[k] == refseq) if any(full[k] == refseq for k in ids) else None
gate = dict(crchr2_full_sequence_in_catalogue=cr2 is not None, catalogue_id=cr2)
numbering = {}
if cr2:
    start = dom[cr2]; off = refseq.find(start); assert off >= 0 and refseq.count(start) == 1
    for label in aln:
        a = aln[label][cr2]; pos = off; colmap = {}
        for c, ch in enumerate(a):
            if ch != "-":
                pos += 1; colmap[pos] = c
        numbering[label] = colmap
    want = {83: "E", 90: "E", 97: "E", 101: "E", 123: "E", 253: "D"}
    gate["residues"] = {p: refseq[p - 1] for p in want}
    gate["G3_residues_ok"] = all(refseq[p - 1] == w for p, w in want.items())
    gate["positions_inside_domain"] = {p: (p in numbering["linsi"]) for p in want}
    with (ROOT / "crchr2_numbering_linsi.tsv").open("w") as f:
        f.write("crchr2_position\talignment_column_0based\n")
        for p, c in sorted(numbering["linsi"].items()): f.write(f"{p}\t{c}\n")
    with (ROOT / "crchr2_numbering_auto.tsv").open("w") as f:
        f.write("crchr2_position\talignment_column_0based\n")
        for p, c in sorted(numbering["auto"].items()): f.write(f"{p}\t{c}\n")
(ROOT / "alignment_qc.json").write_text(json.dumps(dict(
    utc=datetime.now(timezone.utc).isoformat(), mafft=mver, n_sequences=len(ids), input_sha256=hashlib.sha256(inp.read_bytes()).hexdigest(),
    alignments=meta, gate_G3=gate, lineage_counts={k: sum(1 for l in lin if l["lineage"] == k) for k in sorted({l["lineage"] for l in lin})},
    exact_duplicate_groups=len(exact), group99=len(set(g[0.99])), group95=len(set(g[0.95])), group90=len(set(g[0.90])), clusters40=len(set(c40))), indent=2, default=str))
print(json.dumps(json.loads((ROOT / "alignment_qc.json").read_text()), indent=1))
