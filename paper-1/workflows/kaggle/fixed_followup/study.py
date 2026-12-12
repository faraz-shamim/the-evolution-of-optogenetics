"""Adjudicated event dates and a complementary alias/species search, on Kaggle."""
import csv
import re
from datetime import date
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests

src,out=Path('/kaggle/input'),Path('/kaggle/working')
assert src.exists() and out.exists()
def read(name):
    path,=src.rglob(name)
    with path.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows,fields):
    with (out/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fields,delimiter='\t')
        w.writeheader()
        w.writerows(rows)
baseline=read('mbio.01656-21-sd001.xlsx-sheet0.tsv')
r=baseline[129-2]
assert (r['Tested?'],r['Transcript name'])==('N','1KP_QXSZ_2010086.p1')
dates=[('preprint','2023-06-09','10.1101/2023.06.09.544329'),('reviewed preprint','2023-09-12','10.7554/eLife.90100.1'),('version of record','2024-10-14','10.7554/eLife.90100')]
rows=[dict(row=129,transcript=r['Transcript name'],symbol='MsACR1',organism=r['Source organism'],endpoint='ND7/23 whole-cell photocurrent, natural opsin domain',report=kind,date=d,doi=doi,days=(date.fromisoformat(d)-date(2021,7,20)).days) for kind,d,doi in dates]
write('verified_report_history.tsv',rows,list(rows[0]))
classes={'Chlorophyceae','Chlorodendrophyceae','Pedinophyceae','Trebouxiophyceae','Ulvophyceae','Mamiellophyceae','Nephroselmidophyceae','Pyramimonadophyceae'}
risk=[r for r in baseline if r['Phylogenetic class'].strip('; ') in classes and r['Tested?'].strip().upper()=='N' and r['Sequence'].strip()]
genera=sorted({r['Source organism'].split()[0] for r in risk if r['Source organism']})
alias=sorted({s.strip() for r in risk for s in [r['Genbank Accession Number'],r['Transcript name'],r['Protein Name']] if len(s.strip())>=4})
queries=[]
for i in range(0,len(alias),6):
    queries.append(('identifier','('+' OR '.join('"'+s+'"' for s in alias[i:i+6])+')'))
for g in genera:
    queries.append(('genus',f'(TITLE_ABS:"{g}" AND TITLE_ABS:(channelrhodopsin* OR channelopsin* OR photocurrent*))'))
queries.append(('verified alias','"MsACR1"'))
def search(pair):
    method,q=pair
    q+=' AND FIRST_PDATE:[2021-07-21 TO 2026-12-03]'
    def request():
        r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params=dict(query=q,format='json',pageSize=100),timeout=(6,12))
        r.raise_for_status()
        return r.json()
    try:
        try: j=request()
        except requests.RequestException: j=request()
        count=j['hitCount']
        matches=[dict(method=method,query=q,date=d.get('firstPublicationDate',''),id=d.get('id',''),doi=d.get('doi',''),title=d.get('title','')) for d in j['resultList']['result']]
        return dict(method=method,query=q,hits=count,returned=len(matches),error=''),matches
    except Exception as e: return dict(method=method,query=q,hits='',returned=0,error=str(e)),[]
receipts=[]
matches=[]
with ThreadPoolExecutor(max_workers=6) as pool:
    for receipt,hit in pool.map(search,queries): receipts.append(receipt);matches.extend(hit)
write('targeted_query_log.tsv',receipts,list(receipts[0]))
write('targeted_publications.tsv',matches,['method','query','date','id','doi','title'])
