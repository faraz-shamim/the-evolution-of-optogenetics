"""Recover timed-out Europe PMC searches through NCBI's separate PMC search service."""
import csv
import time
from pathlib import Path
import requests
src,out=Path('/kaggle/input'),Path('/kaggle/working')
assert src.exists() and out.exists()
p,=src.rglob('targeted_query_log.tsv')
with p.open() as f: failed=[r for r in csv.DictReader(f,delimiter='\t') if r['error']]
with (out/'recovered_queries.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['method','query','total','PMC_ids','error'])
    for r in failed:
        q=r['query'].split(' AND FIRST_PDATE:')[0].replace('TITLE_ABS:','')
        q+=' AND ("2021/07/21"[pdat] : "2026/12/03"[pdat])'
        if r['method']=='genus':
            g=q.split('"')[1]
            q=f'("{g}"[Title/Abstract] AND (channelrhodopsin*[Title/Abstract] OR channelopsin*[Title/Abstract] OR photocurrent*[Title/Abstract])) AND ("2021/07/21"[pdat] : "2026/12/03"[pdat])'
        try:
            res=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=dict(db='pmc',term=q,retmode='json',retmax=200),timeout=25)
            res.raise_for_status()
            j=res.json()['esearchresult']
            w.writerow([r['method'],q,j['count'],'|'.join('PMC'+s for s in j['idlist']),''])
        except Exception as e: w.writerow([r['method'],q,'','',str(e)])
        time.sleep(.5)
