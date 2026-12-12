"""Diagnostic only (not a protocol run): why did Entrez-limited remote BLASTP against nr return 0 rows?

Submits small BLASTP jobs with the CrChR1 domain and different Entrez limits, prints hit counts.
Generic tool name, no personal identifiers. Usage: python -I blast_diag.py <queries.fasta> <outdir>
"""
import gzip
import re
import sys
import time
from pathlib import Path
import requests

BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
TOOL = "seq-date-audit"
fasta_all = Path(sys.argv[1]).read_text()
fasta = ">CrChR1" + fasta_all.split(">CrChR1")[1].split(">")[0]
out = Path(sys.argv[2]); out.mkdir(exist_ok=True, parents=True)
TESTS = {
    "none": "",
    "chlorophyta": "Chlorophyta[ORGN]",
    "cr_pdat_2002": "Chlamydomonas reinhardtii[ORGN] AND 1900/01/01:2002/06/28[PDAT]",
    "pdat_2002_only": "1900/01/01:2002/06/28[PDAT]",
    "chlorophyta_pdat_2003": "Chlorophyta[ORGN] AND 1900/01/01:2003/11/13[PDAT]",
}
which = sys.argv[3:] or list(TESTS)
s = requests.Session()
for name in which:
    ent = TESTS[name]
    data = dict(CMD="Put", PROGRAM="blastp", DATABASE="nr", QUERY=fasta, EXPECT=0.001, HITLIST_SIZE=200,
                FORMAT_TYPE="XML", TOOL=TOOL)
    if ent:
        data["ENTREZ_QUERY"] = ent
    t = s.post(BLAST, data=data, timeout=(15, 120)).text
    rid = re.search(r"RID = (\S+)", t).group(1)
    print(name, "RID", rid, flush=True)
    began = time.time()
    time.sleep(20)
    while True:
        info = s.get(BLAST, params=dict(CMD="Get", FORMAT_OBJECT="SearchInfo", RID=rid, TOOL=TOOL), timeout=(15, 90)).text
        st = re.search(r"Status=(\w+)", info)
        st = st.group(1) if st else "NO_STATUS"
        if st != "WAITING":
            break
        if time.time() - began > 1500:
            st = "TIMEOUT"; break
        time.sleep(30)
    if st != "READY":
        print(name, "status", st, flush=True); time.sleep(12); continue
    x = s.get(BLAST, params=dict(CMD="Get", RID=rid, FORMAT_TYPE="XML", HITLIST_SIZE=200, ALIGNMENTS=200,
                                 DESCRIPTIONS=200, TOOL=TOOL), timeout=(15, 300)).content
    (out / f"diag_{name}.xml.gz").write_bytes(gzip.compress(x))
    txt = x.decode("utf8", "replace")
    hits = re.findall(r"<Hit_accession>(.*?)</Hit_accession>", txt)
    dbnum = re.findall(r"<Statistics_db-num>(\d+)</Statistics_db-num>", txt)
    print(name, "limit=", repr(ent), "hits", len(hits), "db-num", dbnum[:2], "first", hits[:6], flush=True)
    time.sleep(12)
