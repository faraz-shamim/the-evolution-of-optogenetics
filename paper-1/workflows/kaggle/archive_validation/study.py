"""Validate archive leads and retrieve bibliographic receipts on Kaggle."""
from pathlib import Path
import requests, csv, json, io, re, platform, sys
from openpyxl import load_workbook
from importlib.metadata import version
src,out=Path('/kaggle/input'),Path('/kaggle/working')
assert src.is_dir() and out.is_dir()
def save(name, rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0],delimiter='\t'); w.writeheader(); w.writerows(rows)
def response(url):
    r=requests.get(url,timeout=25)
    r.raise_for_status()
    return r
with next(src.rglob('file_inventory.tsv')).open() as f: inv=list(csv.DictReader(f,delimiter='\t'))
sheets=[]
for r in inv:
    if r['container']!='PMC7979833' or not r['path'].endswith(('MOESM3_ESM.xlsx','MOESM9_ESM.xlsx')):continue
    wb=load_workbook(io.BytesIO(response(r['url']).content),read_only=True,data_only=True)
    for sh in wb:
        rows=sh.values
        for i,row in enumerate(rows,1):
            text=' | '.join(str(v) for v in row if v is not None)
            if i<=4 or re.search(r'reinhardtii|CrChR[12]',text,re.I):
                sheets.append(dict(file=r['path'],sheet=sh.title,row=i,fields=re.sub('[A-Za-z]{20,}','[long string]',text)[:500]))
save('supplement_inspection.tsv',sheets)
deposits=[]
for n in ['24142683','18405187','18404927','7796335','13905478']:
    try:
        j=response('https://zenodo.org/api/records/'+n).json()
        info=j['metadata']
        deposits.append(dict(id=n,date=info.get('publication_date',''),title=info['title'],description=re.sub('<[^>]*>',' ',info.get('description',''))[:1200],files=' | '.join(f['key'] for f in j['files'])[:1800],error=''))
    except Exception as e: deposits.append(dict(id=n,date='',title='',description='',files='',error=str(e)))
save('deposit_review.tsv',deposits)
refs=[]
for doi in ['10.1128/msystems.00405-22','10.1038/s42003-021-01878-9','10.1038/s41592-019-0583-8']:
    j=response('https://api.crossref.org/works/'+doi).json()['message']
    refs.append(dict(doi=doi,title=j['title'][0],authors=' and '.join(a.get('family','')+', '+a.get('given','') for a in j['author']),journal=j['container-title'][0],year=j['published']['date-parts'][0][0]))
save('reference_receipts.tsv',refs)
(out/'runtime.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),packages={p:version(p) for p in ['requests','openpyxl','scipy','numpy','pandas','matplotlib','biopython'] if __import__('importlib').util.find_spec('Bio' if p=='biopython' else p)}),indent=2))
