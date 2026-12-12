"""Documentary research only. Retrieve seven hash-identified public documents and bibliographic metadata."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv, hashlib, json, requests, time, sys
import xml.etree.ElementTree as ET
root=Path(__file__).resolve().parents[3]
res=root/'results/record_review'
cache=root/'downloads/record_review'
for d in [res,cache]: d.mkdir(exist_ok=True,parents=True)
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as h: return list(csv.DictReader(h,delimiter='\t'))
def table(name,data):
    with (res/(name+'.tsv')).open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)
def get(url,params=None,attempts=3):
    for step in range(attempts):
        try:
            r=requests.get(url,params=params,timeout=(15,55))
            r.raise_for_status()
            return r.content
        except Exception as exc:
            if step==attempts-1:raise
            print('retry',url[:55],str(exc)[:120],flush=True)
            time.sleep(2+2*step)
def digest(b):return hashlib.sha256(b).hexdigest()
def archives():
    a=root/'results/archive_selection'
    inv={(x['container'],x['path']):x for x in rows(a/'file_inventory.tsv')}
    chosen=[x for x in rows(a/'file_screen.tsv') if x['focal'] and x['alternative']]
    assert len(chosen)==7
    def one(pair):
        i,x=pair
        y=inv[x['container'],x['path']]
        name=Path(x['path']).name
        dst=cache/name
        for f in [dst,root/'data/raw/primary-sources'/x['path'].replace('/','__'),root/'data/raw'/name]:
            if f.is_file() and digest(f.read_bytes())==x['sha256']:
                b=f.read_bytes()
                break
        else:
            assert y['url'].startswith(('https://pmc-oa-opendata.s3.amazonaws.com/','https://raw.githubusercontent.com/'))
            b=get(y['url'])
        assert digest(b)==x['sha256'],(name,len(b),digest(b))
        dst.write_bytes(b)
        print('Verified',i,name,len(b),flush=True)
        return dict(file_id='A'+str(i),name=name,bytes=len(b),sha256=digest(b),url=y['url'])
    with ThreadPoolExecutor(4) as ex:data=list(ex.map(one,enumerate(chosen,1)))
    table('source_receipts',data)
phrases={
 'expanded':[['channelrhodopsin*','channelopsin*','CrChR1','CrChR2'],['alga*','chlorophy*','Chlamydomonas','opsin*','natural','homolog*'],['discovery','sequencing','screening','selection','origins','catalogue','catalog','inventory','library','characterization of opsins','opsin screen','opsin screens','diversity','bibliometric*','ascertainment','bias','systematic comparison']],
 'coverage':[['channelrhodopsin*','channelopsin*','opsin*'],['algal transcriptom*','green algae','chlorophy*','algal species','natural channelrhodopsin*','taxonomic distribution','channelrhodopsin diversity','diversity of channelrhodopsin*','opsin screen*','opsin library','natural homolog*'],['photocurrent*','screen*','optogenetic*','discover*','electrophysiolog*','current*','characteriz*','candidate*']],
 'attention':[['channelrhodopsin*','channelopsin*','optogenetic*','CrChR1','CrChR2'],['bibliometric*','scientometric*','metascience','meta-research','research attention','research bias','selection bias','publication bias','ascertainment bias','preferential selection','research trend*','research landscape','historical bias','citation bias','sampling bias','understudied','neglected protein*']],
 'candidates':[['channelrhodopsin*','channelopsin*','CrChR1','CrChR2'],['screen*','candidate*','library','libraries','catalog*','systematic*','survey*','mining','comparative analysis','high-throughput'],['natural*','alga*','Chlamydomonas','homolog*','diversity','discover*','microbial','novel opsin*','genom*','transcriptom*']],
 'history':[['channelrhodopsin*','channelopsin*','CrChR1','CrChR2'],['history','historical','first discovery','discovery of channelrhodopsin*','origins of optogenetics','early development','discovery process','serendipity','selection of channelrhodopsin*']],
}
def query(group,db):
    def term(t):
        s='"'+t+'"' if ' ' in t or '-' in t else t
        return s+'[tiab]' if db=='PubMed' else 'TITLE_ABS:'+s
    return ' AND '.join('('+' OR '.join(term(t) for t in terms)+')' for terms in phrases[group])+(' AND ("1800/01/01"[dp] : "2026/12/12"[dp])' if db=='PubMed' else ' AND FIRST_PDATE:[1800-01-01 TO 2026-12-12]')
def pm(group):
    q=query(group,'PubMed')
    base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    file=cache/('pm_'+group+'.json')
    if not file.exists():
        time.sleep(.5)
        file.write_bytes(get(base+'esearch.fcgi',dict(db='pubmed',term=q,retmode='json',retmax=9900)))
    s=json.loads(file.read_bytes())['esearchresult']
    ids=s['idlist']
    print(group,'PubMed',s['count'],s.get('warninglist',''),flush=True)
    assert len(ids)==int(s['count'])
    out=[]
    def tx(x):return ' '.join(''.join(x.itertext()).split()) if x is not None else ''
    for i in range(0,len(ids),85):
        f=cache/f'pm_{group}_{i}.xml'
        if not f.exists():
            time.sleep(.6)
            f.write_bytes(get(base+'efetch.fcgi',dict(db='pubmed',id=','.join(ids[i:i+85]),retmode='xml')))
        for x in ET.fromstring(f.read_bytes()).findall('PubmedArticle'):
            m=x.find('MedlineCitation')
            out.append(dict(db='PubMed',group=group,pmid=tx(m.find('PMID')),doi=tx(x.find(".//ArticleId[@IdType='doi']")),title=tx(m.find('Article/ArticleTitle')),abstract=tx(m.find('Article/Abstract')),year=tx(m.find('.//PubDate/Year')),source='MED',local_id=tx(m.find('PMID'))))
    assert set(ids)=={x['pmid'] for x in out}
    return q,out
def ep(group):
    if group=='attention':
        q='TITLE_ABS:(channelrhodopsin OR channelrhodopsins OR optogenetics OR optogenetic OR CrChR1 OR CrChR2) AND TITLE_ABS:(bibliometric OR bibliometrics OR scientometric OR metascience OR "meta-research" OR "research attention" OR "research bias" OR "selection bias" OR "publication bias" OR "ascertainment bias" OR "preferential selection" OR "research trends" OR "research landscape" OR "historical bias" OR "citation bias" OR "sampling bias" OR understudied) AND FIRST_PDATE:[1800-01-01 TO 2026-12-12]'
    elif group=='citing24509633':
        q='CITES:24509633_MED AND TITLE_ABS:(channelrhodopsin OR channelrhodopsins OR channelopsin OR channelopsins) AND TITLE_ABS:(screen OR screening OR screened OR candidate OR candidates OR algae OR algal OR homolog OR homologs OR catalog OR mining OR library OR diversity OR bibliometric) AND FIRST_PDATE:[1800-01-01 TO 2026-12-12]'
    elif group.startswith('citing'):
        q='CITES:'+group[6:]+'_MED AND (TITLE_ABS:channelrhodopsin* OR TITLE_ABS:channelopsin*) AND (TITLE_ABS:screen* OR TITLE_ABS:candidate* OR TITLE_ABS:alga* OR TITLE_ABS:homolog* OR TITLE_ABS:catalog* OR TITLE_ABS:mining OR TITLE_ABS:library OR TITLE_ABS:diversity OR TITLE_ABS:bibliometric*) AND FIRST_PDATE:[1800-01-01 TO 2026-12-12]'
    else:q=query(group,'EuropePMC')
    out=[]
    cursor='*'
    while True:
        f=cache/f'ep_{group}_{len(out)}.json'
        if not f.exists():f.write_bytes(get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',dict(query=q,format='json',pageSize=150 if group in ['history','candidates','citing34281394'] else 50,cursorMark=cursor,resultType='core')))
        j=json.loads(f.read_bytes())
        docs=j['resultList']['result']
        for x in docs:
            out.append(dict(db='EuropePMC',group=group,pmid=x.get('pmid',''),doi=x.get('doi',''),title=x.get('title',''),abstract=x.get('abstractText',''),year=x.get('pubYear',''),source=x['source'],local_id=x['id']))
        if len(out)==j['hitCount']:break
        assert docs and cursor!=j['nextCursorMark']
        cursor=j['nextCursorMark']
    print(group,'EuropePMC',len(out),flush=True)
    return q,out
def literature():
    queries=[]; records=[];errors=[]
    def fetch(pair):
        fn,g=pair
        try:
            q,data=fn(g)
            db='PubMed' if fn==pm else 'EuropePMC'
            queries.append(dict(database=db,group=g,query=q,retrieved=len(data),search_date='2026-12-12'))
            records.extend(data)
        except Exception as e:
            print('FAILED',fn.__name__,g,str(e)[:290],flush=True)
            errors.append(g)
    with ThreadPoolExecutor(3) as ex:
        tasks=[ex.submit(fetch,(ep,g)) for g in [*phrases,'citing34281394','citing24509633']]
        for g in phrases:fetch((pm,g))
        for f in tasks:f.result()
    if records:
        records.sort(key=lambda x:(x['db'],x['group'],x['source'],x['local_id']))
        table('queries',sorted(queries,key=lambda x:(x['database'],x['group'])))
        (cache/'records.json').write_text(json.dumps(records,ensure_ascii=False),encoding='utf8')
    if errors:raise ValueError(errors)
if __name__=='__main__':
    if 'archive' in sys.argv:archives()
    if 'literature' in sys.argv:literature()
