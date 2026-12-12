"""Archive discovery and documentary triage. Execute on private Kaggle CPU."""
from pathlib import Path
import io, re, csv, json, hashlib, zipfile, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree as ET
import requests
from openpyxl import load_workbook
src,out=Path('/kaggle/input'),Path('/kaggle/working')
assert src.is_dir() and out.is_dir()
def write(name,rows,fields):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
def get(url,**params):
    for i in range(2):
        try:
            r=requests.get(url,params=params or None,timeout=(5,23))
            r.raise_for_status()
            return r
        except requests.RequestException:
            if i: raise
            time.sleep(1)
discovery=[]; logs=[]; inventory=[]; files=[]
def receipt(where,query,total,returned,error=''):
    logs.append(dict(source=where,query=query,total=total,returned=returned,error=error))
for q in ['channelrhodopsin screen','channelrhodopsin library','channelrhodopsin candidates','channelrhodopsin optogenetics']:
    try:
        d=get('https://api.github.com/search/repositories',q=q,per_page=30).json()
        for a in d['items']:
            discovery.append(dict(platform='GitHub',query=q,id=a['full_name'],date=a['created_at'],description=a['description'] or '',url=a['html_url']))
        receipt('GitHub',q,d['total_count'],len(d['items']))
    except Exception as e: receipt('GitHub',q,'',0,str(e))
for q in ['titles.title:channelrhodopsin*','titles.title:opsin AND (titles.title:screen* OR titles.title:librar*)']:
    try:
        d=get('https://api.datacite.org/dois',query=q,**{'page[size]':100}).json()
        while d.get('links',{}).get('next') and len(d['data'])<1000:
            nxt=get(d['links']['next']).json()
            d['data'].extend(nxt['data'])
            d['links']=nxt['links']
        for item in d['data']:
            a=item['attributes']
            discovery.append(dict(platform='DataCite',query=q,id=item['id'],date=a.get('published',''),description=a['titles'][0]['title'],url=a['url']))
        receipt('DataCite',q,d['meta']['total'],len(d['data']))
    except Exception as e: receipt('DataCite',q,'',0,str(e))
repos={'fhalab/channels':'','BejaLab/ACRs':'','TeamPrigge/lab_articles':'Oppermann_Rozenberg_Fabrin_et_al_24','VisualPhysiologyDB/visual-physiology-opsin-db':''}
for a in discovery:
    if a['platform']=='GitHub' and re.search('screen|library|candidate',a['description']+' '+a['id'],re.I):
        repos.setdefault(a['id'],'')
for repo,prefix in list(repos.items())[:14]:
    try:
        u='https://api.github.com/repos/'+repo
        c=get(u+'/commits',per_page=1).json()[0]
        sha,date=c['sha'],c['commit']['committer']['date']
        d=get(u+'/git/trees/'+sha,recursive=1).json()
        paths=[t for t in d['tree'] if t['type']=='blob' and t['path'].startswith(prefix)]
        receipt(repo,sha,len(paths),len(paths),'tree truncated' if d['truncated'] else '')
        for t in paths:
            p=t['path'];size=t.get('size',0)
            url=f'https://raw.githubusercontent.com/{repo}/{sha}/{p}'
            inventory.append(dict(container=repo,version=sha,date=date,path=p,size=size,url=url))
    except Exception as e:receipt(repo,'tree','',0,str(e))
for pmc in ['PMC3943671','PMC3253254','PMC4165888','PMC8406140','PMC11473104','PMC5380088','PMC6858556','PMC6422097','PMC7979833']:
    try:
        host='https://pmc-oa-opendata.s3.amazonaws.com/'
        root=ET.fromstring(get(host,**{'list-type':2,'prefix':pmc+'.'}).content)
        items=root.findall('{*}Contents'); versions=[t.findtext('{*}Key').split('/')[0] for t in items]
        version=max(versions,key=lambda s:int(s.split('.')[-1])) if versions else ''
        for t in items:
            p=t.findtext('{*}Key')
            if p.startswith(version+'/') and not re.search(r'/PMC\d+\.\d+\.',p):
                inventory.append(dict(container=pmc,version=version,date=t.findtext('{*}LastModified'),path=p,size=int(t.findtext('{*}Size')),url=host+p))
        receipt(pmc,'NLM archive',len(items),sum(r['container']==pmc for r in inventory))
    except Exception as e: receipt(pmc,'listing','',0,str(e))
focal=re.compile(r'\breinhardtii\b|\bCrChR[12]\b|\bAF50896[56]\b',re.I)
alt=re.compile(r'\b(?:Volvox|Carteria|Tetraselmis|Chloromonas|Stigeoclonium|Chrimson|Chronos|VChR1|CoChR|MsACR1|augustae|noctigama)\b',re.I)
role=re.compile(r'\b(?:candidates?|excluded|not tested|untested|no detectable|passed over|selected|failed|controls?|reference)\b',re.I)
eligible_ext={'.xlsx','.csv','.tsv','.txt','.md','.pdf','.fas','.fasta','.fa','.docx'}
def inspect(r):
    ext=Path(r['path']).suffix.lower()
    rec=dict(container=r['container'],path=r['path'],sha256='',focal='',alternative='',roles='',status='')
    try:
        b=get(r['url']).content
        rec['sha256']=hashlib.sha256(b).hexdigest()
        if ext=='.xlsx':
            w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            s='\n'.join(' '.join(str(v) for v in row if v is not None) for sh in w for row in sh.values)
        elif ext=='.pdf':
            s=subprocess.check_output(['pdftotext','-','-'],input=b,stderr=subprocess.DEVNULL).decode(errors='replace')
        elif ext=='.docx':
            s=' '.join(ET.fromstring(zipfile.ZipFile(io.BytesIO(b)).read('word/document.xml')).itertext())
        else: s=b.decode(errors='replace')
        for col,p in [('focal',focal),('alternative',alt),('roles',role)]:
            rec[col]='|'.join(sorted(set(m.group().lower() for m in p.finditer(s))))
        rec['status']='screened' if s.strip() else 'no extractable text'
    except Exception as e: rec['status']=str(e)
    return rec
selected=[]
for container in sorted({r['container'] for r in inventory}):
    items=[r for r in inventory if r['container']==container and int(r['size'])<=10000000 and Path(r['path']).suffix.lower() in eligible_ext]
    items.sort(key=lambda r:(not bool(re.search('candidate|screen|select|suppl|data|readme|table',r['path'],re.I)),r['path']))
    selected+=items[:40]
with ThreadPoolExecutor(max_workers=6) as pool: files=list(pool.map(inspect,selected))
write('archive_search.tsv',discovery,['platform','query','id','date','description','url'])
write('archive_log.tsv',logs,['source','query','total','returned','error'])
write('file_inventory.tsv',inventory,['container','version','date','path','size','url'])
write('file_screen.tsv',files,['container','path','sha256','focal','alternative','roles','status'])
# Resolve a dated Git snapshot at the publication of the associated experiment.
hist=[]
for repo,cut in [('BejaLab/ACRs','2024-10-14'),('TeamPrigge/lab_articles','2024-10-14'),('fhalab/channels','2019-10-13')]:
    try:
        c=get('https://api.github.com/repos/'+repo+'/commits',until=cut+'T23:59:59Z',per_page=1).json()
        if not c:
            hist.append(dict(repo=repo,cutoff=cut,sha='',date='',note='no reachable commit by cutoff'));continue
        sha=c[0]['sha']
        tree=get('https://api.github.com/repos/'+repo+'/git/trees/'+sha,recursive=1).json()
        hits=[t['path'] for t in tree.get('tree',[]) if re.search('candidat|select|exclude|screen|roster|tested|untested|readme|dataset|\.xlsx$',t['path'],re.I)]
        hist.append(dict(repo=repo,cutoff=cut,sha=sha,date=c[0]['commit']['committer']['date'],note=' | '.join(hits)[:12000] or 'no matching path'))
    except Exception as e: hist.append(dict(repo=repo,cutoff=cut,sha='',date='',note=str(e)))
write('dated_snapshots.tsv',hist,['repo','cutoff','sha','date','note'])
# Preserve candidate-relevant sheet headings rather than raw sequences.
headers=[]
for r in inventory:
    if not r['path'].lower().endswith('.xlsx') or r['container'] not in ('BejaLab/ACRs','PMC6858556','fhalab/channels') or int(r['size'])>10000000: continue
    try:
        book=load_workbook(io.BytesIO(get(r['url']).content),read_only=True,data_only=True)
        for sh in book:
            for ix,row in enumerate(sh.iter_rows(max_row=5,values_only=True),1):
                line=' | '.join(str(v)[:140] for v in row[:35] if v is not None)
                line=re.sub(r'[A-Z]{20,}', '[sequence omitted]',line)
                if line: headers.append(dict(source=r['container'],path=r['path'],sheet=sh.title,row=ix,text=line[:1200]))
    except Exception as e: headers.append(dict(source=r['container'],path=r['path'],sheet='',row='',text=str(e)))
write('workbook_structure.tsv',headers,['source','path','sheet','row','text'])
from collections import Counter
(out/'coverage.json').write_text(json.dumps(dict(index_rows=len(discovery),inventory_files=len(inventory),examined=len(files),screened=sum(r['status']=='screened' for r in files),cooccurring=sum(bool(r['focal'] and r['alternative']) for r in files),repositories=len(repos),limits='40 eligible files per container, up to 10 MB each; unindexed and unsupported files unassessed'),indent=2))
print('Archive retrieval complete:',len(discovery),len(inventory),len(files))

