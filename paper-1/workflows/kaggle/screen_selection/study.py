"""Run the candidate-pool audit on private Kaggle CPU."""
from pathlib import Path
from collections import Counter
import csv, hashlib, json, re, subprocess
from xml.etree import ElementTree as ET
import requests
from openpyxl import load_workbook

src, out = Path('/kaggle/input'), Path('/kaggle/working')
assert src.is_dir() and out.is_dir()
def write(file, rows, columns):
    with (out/file).open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t'); w.writeheader(); w.writerows(rows)
book,=src.rglob('PMC8406140.1__mbio.01656-21-sd001.xlsx')
assert hashlib.sha256(book.read_bytes()).hexdigest()=='820e0e6fc1a8c6978ed0e668ad40957bee72e1c6c43990bbdaea7e3848d768c6'
it=load_workbook(book,read_only=True,data_only=True).worksheets[0].values
header=next(it)
classes='Chlorophyceae Chlorodendrophyceae Pedinophyceae Trebouxiophyceae Ulvophyceae Mamiellophyceae Nephroselmidophyceae Pyramimonadophyceae'.split()
rows=[]
for i,values in enumerate(it,2):
    r={k:str(v or '').strip() for k,v in zip(header,values)}
    if not r['Sequence'] or r['Phylogenetic class'].strip('; ') not in classes: continue
    rows.append(dict(row=i,species=r['Source organism'],group='focal' if r['Source organism']=='Chlamydomonas reinhardtii' else 'other',protein=r['Protein Name'],accession=r['Genbank Accession Number'],sequence_source=r['Reference Sequence'],current_source=r['Reference Currents'],tested=r['Tested?'],functional=r['Functional?'],transcript=r['Transcript name']))
write('green_algal_candidates.tsv',rows,list(rows[0]))
tables=[]
for frame,subset in [('2021 newly listed as this study',[r for r in rows if 'this study' in r['sequence_source'].lower()]),('2021 all historical entries',rows),('2014 sequence source in 2021 inventory',[r for r in rows if 'klapoetke' in r['sequence_source'].lower()])]:
    for group in ('focal','other'):
        g=[r for r in subset if r['group']==group]
        tables.append(dict(frame=frame,group=group,entries=len(g),historically_tested=sum(r['tested']=='Y' for r in g),historical_negative=sum(r['tested']=='Y' and r['functional']=='N' for r in g),explicit_untested=sum(r['tested']=='N' for r in g),this_study_current=sum('this study' in r['current_source'].lower() for r in g),this_study_negative=sum('this study' in r['current_source'].lower() and r['functional']=='N' for r in g)))
write('decision_frames.tsv',tables,list(tables[0]))
def fetch(url,params=None):
    r=requests.get(url,params=params,timeout=(10,40))
    r.raise_for_status();return r
errors=[]
pdf=out/'source.pdf'
try:
    r=fetch('https://synthneuro.org/wp-content/uploads/2021/08/14-03-klapoetke-FULL-ADDENDUM-FULL.pdf')
    pdf.write_bytes(r.content)
    text=subprocess.check_output(['pdftotext','-layout',str(pdf),'-']).decode()
    pages=text.split('\f')
    table=[]
    for i,page in enumerate(pages,1):
        if len(re.findall(r'KF992\d+',page))>=8:
            table.extend(dict(gene=m[1],accession=m[2],published_label=m[3].strip()) for m in re.finditer(r'^\s*(\d+)\s+(KF992\d+)\s+(.+)$',page,re.M))
        if ('Phylogenetic relation' in page or 'Phylogenetic relation' in pages[max(i-2,0)]) and ('gene' in page.lower() and ('gene124' in page.lower() or 'did not test' in page.lower())):
            subprocess.run(['pdftoppm','-f',str(i),'-l',str(i),'-scale-to','1600','-singlefile','-png',str(pdf),str(out/'figure1')],check=True)
    write('2014_numbered_discoveries.tsv',table,['gene','accession','published_label'])
    (out/'2014_pdf_receipt.json').write_text(json.dumps(dict(url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),pages=len(pages)-1,numbered=len(table))))
except Exception as e: errors.append(str(e))
finally: pdf.unlink(missing_ok=True)
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
query='(channelrhodopsin*[tiab] OR channelopsin*[tiab]) AND (screen*[tiab] OR candidate*[tiab] OR homolog*[tiab] OR librar*[tiab]) AND (alga*[tiab] OR natural[tiab] OR Chlamydomonas[tiab] OR divers*[tiab] OR mining[tiab]) AND ("1900/01/01"[dp] : "2026/12/04"[dp])'
j=fetch(base+'esearch.fcgi',dict(db='pubmed',term=query,retmax=1000,retmode='json')).json()['esearchresult']
articles=[]
for k in range(0,len(j['idlist']),100):
    x=ET.fromstring(fetch(base+'efetch.fcgi',dict(db='pubmed',id=','.join(j['idlist'][k:k+100]),retmode='xml')).content)
    for a in x.findall('PubmedArticle'):
        ids={n.get('IdType'):n.text for n in a.findall('./PubmedData/ArticleIdList/ArticleId')}
        articles.append(dict(pmid=a.findtext('./MedlineCitation/PMID'),doi=ids.get('doi',''),title=''.join(a.find('.//ArticleTitle').itertext())))
write('publication_search.tsv',articles,['pmid','doi','title'])
(out/'search_receipt.json').write_text(json.dumps(dict(query=query,hits=j['count'],retrieved=len(articles),errors=errors),indent=2))

# Manual panel annotations from the original supplement, page headed
# "Supplementary Figure 1". These are figure-specific, not lifetime outcomes.
positive=set(map(int,'86 74 73 65 89 62 85 87 80 112 90 95 88 93 91 64 77 66 68 97 107 108 109 72 59'.split()))
negative=set(map(int,'67 120 92 115 76 75 71 60 113 114 63 69 70 84 100 79 104 105 103 101 98 106 99 78 61'.split()))
unmarked=set(map(int,'124 116 125 111 119 123 121 122 117 96 110 102 118'.split()))
assert positive.isdisjoint(negative|unmarked) and negative.isdisjoint(unmarked)
assert len(table)==len({r['accession'] for r in table})==61
# Exclude glaucophyte, haptophyte, cryptophyte and streptophyte genera.
outside={'Cyanophora','Pavlova','Gloeochaete','Mesostigma','Proteomonas','Chroomonas','Cryptomonas','Hemiselmis','Rhodomonas'}
audit=[]
for r in table:
    gene=int(r['gene'])
    assert gene in positive|negative|unmarked
    genus,species=r['published_label'].split()[-2:]
    status='detected' if gene in positive else ('no detectable HEK current' if gene in negative else 'unmarked')
    matched=[t for t in rows if r['accession'] in re.findall(r'[A-Z]+\d+',t['accession'])]
    audit.append(dict(**r,genus=genus,species=species,chlorophyte=genus not in outside,figure_status=status,figure_label='gene124alt' if gene==124 else 'gene'+str(gene),later_S1_rows='|'.join(str(t['row']) for t in matched),later_S1_tested='|'.join(t['tested'] for t in matched),later_current_source='|'.join(t['current_source'] for t in matched)))
write('2014_screen.tsv',audit,list(audit[0]))
profile=[]
for name,pool in [('all numbered rows',audit),('numbered chlorophytes',[r for r in audit if r['chlorophyte']])]:
    profile.append(dict(pool=name,entries=len(pool),focal=sum(r['genus']=='Chlamydomonas' and r['species']=='reinhardtii' for r in pool),detected=sum(r['figure_status']=='detected' for r in pool),negative=sum(r['figure_status'].startswith('no detectable') for r in pool),unmarked=sum(r['figure_status']=='unmarked' for r in pool)))
write('2014_profile.tsv',profile,list(profile[0]))
historical=[r for r in tables if r['frame']=='2021 all historical entries']
f,o=historical
(out/'inference.json').write_text(json.dumps(dict(estimand='within-screen selection among equally eligible natural chlorophyte proteins',focal_discovery_candidates_2014=profile[-1]['focal'],fixed_inventory_2021_difference=f['historically_tested']/f['entries']-o['historically_tested']/o['entries'],exclude_controls='no mixed discovery candidate pool identified',formal_test='not estimable',reason='eligibility differs by role; selection denominator unavailable'),indent=2))
