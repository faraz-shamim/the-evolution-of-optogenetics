"""Retrieve selected open articles and metadata from public indexes for manual adjudication."""
from retrieve import root,cache,table,rows,get,digest,ThreadPoolExecutor,json,ET,time
import re
coverage={48:'PMC3119535',49:'PMC3253254',61:'PMC3943671',116:'PMC6197853',153:'PMC8406140',158:'PMC8818676',161:'PMC8956963',168:'PMC9396214',181:'PMC10323434',182:'PMC10415092',225:'PMC13341976',226:'PMC13187731'}
records=json.loads((cache/'screen.json').read_bytes())
def source(n):
    pmc=coverage[n]
    record=records[n-1]
    dst=cache/f'text_{n}.xml'
    src=root/f'data/raw/primary-sources/{pmc}.1__{pmc}.1.xml'
    if src.exists():dst.write_bytes(src.read_bytes())
    if not dst.exists():
        for url in [f'https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml',f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML']:
            try:
                b=get(url,attempts=1)
                if ET.fromstring(b).find('.//body') is not None:
                    dst.write_bytes(b)
                    break
            except Exception as e:print(pmc,str(e)[:130],flush=True)
    if not dst.exists():return dict(no=n,pmc=pmc,doi=record['doi'],paragraphs=0,sha256='unavailable')
    content=dst.read_bytes()
    xml=ET.fromstring(content)
    assert record['doi'] in [x.text.lower() for x in xml.findall('.//article-id') if x.text],record['doi']
    paras=[' '.join(''.join(x.itertext()).split()) for x in xml.findall('.//body//p')]
    (cache/f'text_{n}.txt').write_text('\n'.join(paras),encoding='utf8')
    return dict(no=n,pmc=pmc,doi=record['doi'],paragraphs=len(paras),sha256=digest(content))
with ThreadPoolExecutor(4) as ex:
    data=list(ex.map(source,coverage))
table('article_receipts',data)
for n in [181,158,168,182]:
    doi=records[n-1]['doi']
    for source,url in [('Crossref','https://api.crossref.org/works/'+doi),('OpenAlex','https://api.openalex.org/works/https://doi.org/'+doi),('SemanticScholar','https://api.semanticscholar.org/graph/v1/paper/DOI:'+doi+'?fields=title,abstract,year,externalIds')]:
        dst=cache/f'{source}_{n}.json'
        if dst.exists():continue
        if source=='SemanticScholar': time.sleep(1.1)
        try:
            b=get(url,attempts=1)
            x=json.loads(b)
            dst.write_bytes(b)
        except Exception as e:print(source,n,str(e)[:85],flush=True)
