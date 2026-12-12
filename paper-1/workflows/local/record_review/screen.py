"""De-duplicate bibliographic records and reproduce the reviewed screening ledger."""
from pathlib import Path
import json,csv,html,re,collections
root=Path(__file__).resolve().parents[3]
p=root/'downloads/record_review'
d=root/'results/record_review'
raw=json.loads((p/'records.json').read_bytes())
def clean(t):return ' '.join(re.sub(r'<[^>]*>','',html.unescape(t or '')).split())
def table(name,rows):
    with (d/(name+'.tsv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
pool={}; seen={}; linked=[]
for r in raw:
    title=clean(r['title'])
    keys=[k for k in [r['pmid'],r['doi'].strip().lower(),r['source']+':'+r['local_id']] if k]
    found={seen[k] for k in keys if k in seen}
    assert len(found)<=1
    uid=next(iter(found),keys[0])
    for k in keys:seen[k]=uid
    v=pool.setdefault(uid,dict(id=uid,year=r['year'],title=title,doi=r['doi'].lower(),pmid=r['pmid'],sources=[],abstract=''))
    if not v['doi']: v['doi']=r['doi'].lower()
    if not v['pmid']:v['pmid']=r['pmid']
    v['sources'].append(r['db']+'/'+r['group'])
    if len(clean(r['abstract']))>len(v['abstract']):v['abstract']=clean(r['abstract'])
    linked.append(dict(db=r['db'],group=r['group'],source=r['source'],record=r['local_id'],id=uid))
table('retrieval_links',linked)
records=sorted(pool.values(),key=lambda x:x['id'])
for i,x in enumerate(records,1):
    x['no']=i
    x['sources']='|'.join(x['sources'])
(p/'screen.json').write_text(json.dumps(records,ensure_ascii=False),encoding='utf8')
warn=[]
for f in p.glob('pm_*.json'):
    j=json.loads(f.read_bytes())['esearchresult']
    warn.append(dict(group=f.stem[3:],effective_query=j['querytranslation'],warnings=json.dumps(j.get('warninglist',{}))))
table('pubmed_translation',sorted(warn,key=lambda x:x['group']))
print(len(raw),len(records),sum(not x['abstract'] for x in records))
if (d/'decisions.tsv').exists():
    with (d/'decisions.tsv').open(encoding='utf8') as f: decisions={x['id']:x for x in csv.DictReader(f,delimiter='\t')}
    assert set(decisions)==set(pool)
    for x in records:
        x['abstract_available']=bool(x.pop('abstract'))
        x.update(decisions[x['id']])
    table('screening',records)
    print(collections.Counter(x['decision'] for x in records))
