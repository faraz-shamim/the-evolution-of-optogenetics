"""Build the fixed-release cohort and screen dated publication leads on Kaggle."""
import csv
import hashlib
import io
import json
import re
import subprocess
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import requests
from openpyxl import load_workbook

src, out = Path('/kaggle/input'), Path('/kaggle/working')
assert src.exists() and out.exists()
def file(name):
    path, = src.rglob(name)
    return path
def read(name):
    with file(name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))
def write(name, rows, fields):
    with (out/name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
def fasta(name):
    return {x.splitlines()[0]: ''.join(x.splitlines()[1:]) for x in file(name).read_text().split('>')[1:]}
def get(url, **params):
    for attempt in range(2):
        try:
            r = requests.get(url, params=params, timeout=(5,14))
            r.raise_for_status()
            return r
        except requests.RequestException:
            if attempt: raise
            time.sleep(1)
classes = {'Chlorophyceae','Chlorodendrophyceae','Pedinophyceae','Trebouxiophyceae','Ulvophyceae','Mamiellophyceae','Nephroselmidophyceae','Pyramimonadophyceae'}
registry={r['id']:r for r in read('registry.tsv')}
domains, full = fasta('domains.fasta'), fasta('channelrhodopsins.fasta')
book=file('PMC8406140.1__mbio.01656-21-sd001.xlsx')
assert hashlib.sha256(book.read_bytes()).hexdigest()=='820e0e6fc1a8c6978ed0e668ad40957bee72e1c6c43990bbdaea7e3848d768c6'
sheet=load_workbook(book,read_only=True,data_only=True).worksheets[0]
it=sheet.values
header=next(it)
allrows=[] 
risk=[]
terms={}
seqs={}
for number, values in enumerate(it,2):
    r={k:str(v or '').strip() for k,v in zip(header,values)}
    seq=''.join(r['Sequence'].upper().split())
    group=r['Phylogenetic class'].strip('; ')
    tested=r['Tested?'].upper()
    state=('no sequence' if not seq else 'outside classes' if group not in classes else
           {'N':'untested','Y':'tested'}.get(tested,'unknown'))
    row=dict(row=number,name=r['Protein Name'],organism=r['Source organism'],source_class=group,
             accession=r['Genbank Accession Number'],transcript=r['Transcript name'],tested=tested,
             functional=r['Functional?'],sha256=hashlib.sha256(seq.encode()).hexdigest() if seq else '',disposition=state)
    allrows.append(row)
    if state!='untested': continue
    keys=[k for k,d in domains.items() if d and d in seq and re.match(
        re.escape(' '.join(registry[k]['species'].casefold().split()[:2]))+r'(?:$|[\s,;(/-])',row['organism'].casefold())]
    aliases=[row['name'],row['accession'],row['transcript']]
    if len(keys)==1:
        aliases.extend(registry[keys[0]][k] for k in ('symbol','sequence_name'))
    aliases=sorted({s.strip() for s in aliases if len(s.strip())>=4 and s.strip().lower() not in ('none','unknown','n/a','unnamed','unpublished')})
    terms[number]=aliases
    seqs[number]=seq
    risk.append(dict(row,catalogue='|'.join(keys),whole_match=any(seq==full[k] for k in keys),
        catalogue_current_refs='|'.join(registry[k]['currents_reference'] for k in keys).strip('|'),search_aliases='|'.join(aliases)))
write('release_disposition.tsv',allrows,list(allrows[0]))
write('untested_at_release.tsv',risk,list(risk[0]))
query='((channelrhodopsin*[tiab] OR channelopsin*[tiab] OR "light-gated channels"[tiab]) AND (alga*[tiab] OR natural[tiab] OR diversity[tiab] OR cryptophyte*[tiab] OR chlorophyte*[tiab] OR screening[tiab] OR discovery[tiab] OR characterization[tiab])) AND ("2021/07/21"[epdat] : "2026/12/03"[epdat])'
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
errors=[]
ids=set()
receipts=[]
for mode in ('query','citations'):
    try:
        if mode=='query':
            j=get(base+'esearch.fcgi',db='pubmed',term=query,retmax=10000,retmode='json').json()['esearchresult']
            found=j['idlist']
        else:
            xml=ET.fromstring(get(base+'elink.fcgi',dbfrom='pubmed',db='pubmed',id='34281394',linkname='pubmed_pubmed_citedin').content)
            found=[n.text for n in xml.findall('.//Link/Id')]
        ids.update(found)
        receipts.append([mode,len(found)])
    except Exception as e: errors.append(str(e))
docs=[]
for i in range(0,len(ids),100):
    time.sleep(.5)
    x=ET.fromstring(get(base+'efetch.fcgi',db='pubmed',id=','.join(sorted(ids)[i:i+100]),retmode='xml').content)
    for a in x.findall('PubmedArticle'):
        title=''.join(a.find('.//ArticleTitle').itertext())
        ids2={n.get('IdType'):n.text for n in a.findall('./PubmedData/ArticleIdList/ArticleId')}
        abstract=' '.join(''.join(n.itertext()) for n in a.findall('.//AbstractText'))
        docs.append(dict(pmid=a.findtext('.//PMID'),pmc=ids2.get('pmc',''),doi=ids2.get('doi',''),title=title,abstract=abstract))
assert any(d['pmid']=='39401075' and d['pmc']=='PMC11473104' and d['doi'].lower()=='10.7554/elife.90100' for d in docs)
patterns={n:re.compile('|'.join(r'(?<![A-Za-z0-9])'+re.escape(s)+r'(?![A-Za-z0-9])' for s in v),re.I) for n,v in terms.items() if v}
def scan(doc):
    coverage=[]
    hits=[]
    def check(text,part):
        for n,p in patterns.items():
            m=p.search(text)
            if m: hits.append(dict(pmid=doc['pmid'],row=n,part=part,match=m.group(),context=' '.join(text[max(0,m.start()-110):m.end()+150].split())))
        if part.endswith(('.xlsx','.fas','.fasta','.txt','.csv','.tsv')):
            for n,s in seqs.items():
                if len(s)>=50 and s in text.upper():
                    hits.append(dict(pmid=doc['pmid'],row=n,part=part,match='whole sequence',context='complete S1 sequence in supplement'))
    check(doc['title']+' '+doc['abstract'],'title/abstract')
    if not doc['pmc']: return ['abstract only'],hits
    try:
        prefix=doc['pmc']+'.'
        host='https://pmc-oa-opendata.s3.amazonaws.com/'
        listing=ET.fromstring(get(host,**{'list-type':'2','prefix':prefix}).content)
        entries=[(n.findtext('{*}Key'),int(n.findtext('{*}Size'))) for n in listing.findall('{*}Contents')]
        folders=[k.split('/')[0] for k,s in entries if k.endswith('.xml')]
        if not folders: return ['no OA XML'],hits
        version=max(folders,key=lambda s:int(s.split('.')[-1]))
        for k,size in entries:
            if not k.startswith(version+'/'): continue
            ext=Path(k).suffix.lower()
            if ext not in ('.xml','.pdf','.xlsx','.docx','.txt','.tsv','.csv','.fas','.fasta','.zip','.xls'): continue
            if ext=='.pdf' and Path(k).stem==version: continue
            if size>15000000 or ext in ('.zip','.xls'):
                coverage.append('unexamined '+k); continue
            try:
                data=get(host+k).content
                if ext=='.xml':
                    root=ET.fromstring(data)
                    article_pmid=root.findtext('./front/article-meta/article-id[@pub-id-type="pmid"]')
                    if article_pmid and article_pmid != doc['pmid']: raise ValueError('PMID mismatch')
                    body=root.find('.//body')
                    if body is None: raise ValueError('missing body')
                    txt=' '.join(body.itertext())
                elif ext=='.xlsx':
                    wb=load_workbook(io.BytesIO(data),read_only=True,data_only=True)
                    txt='\n'.join(' '.join(str(v) for v in row if v is not None) for sh in wb for row in sh.values)
                elif ext=='.docx':
                    txt=' '.join(ET.fromstring(ZipFile(io.BytesIO(data)).read('word/document.xml')).itertext())
                elif ext=='.pdf':
                    txt=subprocess.run(['pdftotext','-','-'],input=data,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True).stdout.decode(errors='replace')
                    if not txt.strip(): raise ValueError('image-only')
                else: txt=data.decode(errors='replace')
                check(txt,k)
                coverage.append('screened '+k)
            except Exception as e: coverage.append('failed '+k+' '+str(e))
    except Exception as e: coverage.append(str(e))
    return coverage,hits
hits=[]
with ThreadPoolExecutor(max_workers=10) as pool:
    for d,(coverage,h) in zip(docs,pool.map(scan,docs)):
        d['coverage']=' | '.join(coverage)
        hits.extend(h)
write('publication_screen.tsv',docs,['pmid','pmc','doi','title','coverage'])
write('identifier_hits.tsv',hits,['pmid','row','part','match','context'])
(out/'search.json').write_text(json.dumps(dict(query=query,receipts=receipts,errors=errors,counts=dict(Counter(r['disposition'] for r in allrows)),risk=len(risk),unique=len(set(seqs.values())),docs=len(docs),hits=len(hits)),indent=2))

from datetime import date
summary=[]
for c in sorted(classes):
    rr=[r for r in allrows if r['source_class']==c and r['disposition'] in ('tested','unknown','untested')]
    summary.append(dict(source_class=c,untested=sum(r['disposition']=='untested' for r in rr),tested=sum(r['disposition']=='tested' for r in rr),unknown=sum(r['disposition']=='unknown' for r in rr)))
write('class_summary.tsv',summary,list(summary[0]))
print(json.dumps(dict(screened_bodies=sum(bool(re.search(r'screened [^|]*\.xml',d['coverage'])) for d in docs),
screened_supplement=sum(any('screened ' in part and not re.search(r'/PMC\d+\.\d+\.(xml|txt)$',part.strip()) for part in d['coverage'].split('|')) for d in docs),
names=sum(bool(r['name']) for r in risk),aliases=sum(bool(r['search_aliases']) for r in risk),unique_catalogue=sum(bool(r['catalogue']) and '|' not in r['catalogue'] for r in risk))))
for r in risk:
    yes=(r['row']==129 and r['transcript']=='1KP_QXSZ_2010086.p1')
    r.update(followup='verified published assay' if yes else 'no qualifying report verified',earliest_report='2023-06-09' if yes else '',days_to_report=(date(2023,6,9)-date(2021,7,20)).days if yes else '')
write('untested_at_release.tsv',risk,list(risk[0]))
