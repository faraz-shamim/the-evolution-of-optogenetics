"""Read all original archive members and compare published identifiers and annotation fields."""
from pathlib import Path
import collections, csv, hashlib, re, zipfile
import openpyxl, pypdfium2 as pdf
from xml.etree import ElementTree as ET
root=Path(__file__).resolve().parents[3]
p=root/'downloads/record_review'
d=root/'results/record_review'
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h,delimiter='\t'))
def save(f,header,rows):
    with (d/f).open('w',encoding='utf8',newline='') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(header.split());w.writerows(rows)
manifest=read(d/'source_receipts.tsv')
files={r['file_id']:p/r['name'] for r in manifest}
for x in manifest:
    assert hashlib.sha256(files[x['file_id']].read_bytes()).hexdigest()==x['sha256']
summary=[]; notes=[]; headers=[]; hits=[]; survey=[]; wnames=[]; other=[]
rx=re.compile(r'eligib|pass[ -]?over|passed over|chose[n]?|prioriti[zs]|untested|not tested|not assayed|selected for|screened for|considered for|exclud|select(ed|ion) criteria|not selected|candidate|did not test|unsuccessful|no detectable current|photocurrent|disposition|failed|assay|selection|tested\?',re.I)
focal=re.compile(r'CrChR[12]|reinhardtii|Chrimson|Chronos|AF50896[56]',re.I)
for k in ('A1','A3','A4','A5'):
    with zipfile.ZipFile(files[k]) as z:
        assert z.testzip() is None
        for path in z.namelist():
            if re.search('drawings/|comments|externalLinks|embedding|media',path):
                assert path.endswith('.xml'),path
                text=' '.join(ET.fromstring(z.read(path)).itertext()).strip()
                if text:other.append((k,path,text[:180]))
    w=openpyxl.load_workbook(files[k],read_only=True,data_only=False)
    for sh in w:
        sh.reset_dimensions()
        counts=collections.Counter()
        for i,row in enumerate(sh.iter_rows(values_only=True),1):
            fields=[(j,x) for j,x in enumerate(row,1) if x not in ('',None)]
            if not fields:continue
            counts['rows']+=1;counts['cells']+=len(fields)
            if k=='A5' and i>1 and len(row)>=13 and row[12]:
                survey.append((i,*row[:4],*row[5:7],row[9]))
            if k=='A3' and sh.title!='FASTA' and i>2 and len(row)>1 and row[1]:
                wnames.append(str(row[1]))
            if i<=2:headers.append([k,sh.title,i,' | '.join(str(x)[:65] for j,x in fields[:36])])
            for j,x in fields:
                if not isinstance(x,str):continue
                if x.startswith('='):counts['formulas']+=1
                if rx.search(x):
                    counts['decision_terms']+=1
                    notes.append((k,sh.title,i,j,' '.join(x.split())[:140]))
                if focal.search(x):
                    counts['labels']+=1
                    hits.append((k,sh.title,i,j,' '.join(x.split())[:100]))
        summary.append([k,sh.title,sh.sheet_state]+[counts[z] for z in ['rows','cells','formulas','decision_terms','labels']])
    w.close()
save('sheet_coverage.tsv','id sheet visibility nonempty_rows populated_cells formula_cells decision_term_cells label_cells',summary)
save('label_locations.tsv','id sheet row column value',hits)
save('document_fields.tsv','id sheet row fields',headers)
save('decision_terms.tsv','id sheet row column excerpt',notes)
print(summary, 'Other XML',other[:7], 'review fields',len(notes))
# Independently reconstruct the tested flags and 2014 links from both source documents.
classes={'Chlorodendrophyceae','Chlorophyceae','Mamiellophyceae','Nephroselmidophyceae','Pedinophyceae','Pyramimonadophyceae','Trebouxiophyceae','Ulvophyceae'}
green=[r for r in survey if str(r[3]).strip(' ;') in classes]
print('A5',len(survey),len(green),collections.Counter((r[5],r[6]) for r in green))
assert len(green)==158 and sum(r[5]=='Y' for r in green)==52
assert [r[0] for r in green if r[2] in ('CrChR1','CrChR2')]==[30,31]
doc=pdf.PdfDocument(files['A2'])
pages=[]
for i,page in enumerate(doc,1):
    tx=page.get_textpage().get_text_range().replace('\r','')
    pages.append(tx)
    (p/f'supplement_{i:02d}.txt').write_text(tx,encoding='utf8')
save('pdf_coverage.tsv','page characters label term_matches',[(i,len(t),' '.join(t.split())[:49],len(rx.findall(t))) for i,t in enumerate(pages,1)])
table=dict(re.findall(r'(?m)^(\d+)\s+(KF992\d+)\s','\n'.join(pages[49:51])))
gene_tips=set(re.findall(r'(?i)\bgene(\d+)',pages[3]))
print('A2',len(pages),len(table),len(gene_tips),gene_tips-set(table))
assert len(pages)==55 and len(table)==61 and set(table)<=gene_tips
assert gene_tips-set(table)=={'59','61'}
# Manual visual transcription in top-to-bottom order on page 4. O = circle, X = cross.
labels="""124- 86O 116- 74O 73O 125- 65O 89O 111- 119- 62O 123- 121-
85O 87O 80O 112O 90O 67X 122- 117- 95O 120X 92X 88O 93O 91O 64O
115X 76X 75X 77O 66O 68O 71X 60X 113X 114X 63X 69X 96- 70X 97O
107O 108O 109O 84X 100X 72O 79X 110- 104X 105X 102- 103X 101X
98X 106X 99X 78X 61X 59O 118-""".split()
symbols={'O':'detected','X':'no detectable HEK current','-':'unmarked'}
assert len(labels)==len(gene_tips) and {t[:-1] for t in labels}==gene_tips
save('figure_inventory.tsv','gene accession figure_status',[(t[:-1],table.get(t[:-1],''),symbols[t[-1]]) for t in labels])
links=[]
for g,ac in table.items():
    rows=[r for r in green if ac in re.findall('KF992[0-9]+',str(r[1]))]
    for x in rows:links.append([g,ac,x[0],x[5],x[6],x[7]])
save('independent_links.tsv','gene accession row tested functional cited_source',links)
stored=read(root/'results/screen_selection/2014_screen.tsv')
assert table=={x['gene']:x['accession'] for x in stored}
assert {(g,a,str(i),t) for g,a,i,t,*_ in links}=={(x['gene'],x['accession'],x['later_S1_rows'],x['later_S1_tested']) for x in stored if x['chlorophyte']=='True' and x['later_S1_rows']}
print('links',len(links),len(set(x[2] for x in links)))
# The FASTA is read as a document. Only headers, layout and nonempty payloads are compared.
names=[]; lengths=[]
for ln in files['A6'].read_text(encoding='utf8').splitlines():
    if ln.startswith('>'):
        names.append(ln[1:]);lengths.append(0)
    elif ln.strip():lengths[-1]+=len(ln.strip())
meta=read(files['A7'])
assert all(lengths) and all(None not in r for r in meta)
tidy=lambda s:s.strip().strip('"').strip()
lhs=[tidy(x) for x in names];rhs=[tidy(x['Name']) for x in meta]
print('A6/A7',len(lhs),len(set(lhs)),len(meta),len(meta[0]),'normalized',lhs==rhs)
assert lhs==rhs
assert len(wnames)==len(rhs)==884
assert all(re.sub(r'\s+','',a)==re.sub(r'\s+','',b) for a,b in zip(wnames,rhs))
print('A3 vs A7',len(wnames),sum(re.sub(r'\s+','',a)==re.sub(r'\s+','',b) for a,b in zip(wnames,rhs)))
print('A7 decision fields or terms',[(i,key) for i,r in enumerate(meta,1) for key,value in r.items() if rx.search(key) or rx.search(value)][:20])
save('benchmark_names.tsv','ordinal header_name metadata_name worksheet_name identical_after_trimming repeated_name',[(i,a,b['Name'],wnames[i-1],tidy(a)==tidy(b['Name']),lhs.count(tidy(a))>1) for i,(a,b) in enumerate(zip(names,meta),1)])
