"""Render the archived focal ranks. This plot uses the observed percentile scale."""
from pathlib import Path
import csv, hashlib, json
import matplotlib.pyplot as plt
src,out=Path('/kaggle/input'),Path('/kaggle/working')
assert src.is_dir() and out.is_dir()
path,=src.rglob('focal_ranks.tsv')
with path.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
fig,ax=plt.subplots(figsize=(6.6,2.15),layout='constrained')
for y,(source,label) in enumerate([('CHR00340','CrChR2'),('CHR00351','CrChR1')]):
    group=[r for r in rows if r['id']==source]
    base,=[float(r['percentile']) for r in group if r['method']=='linsi' and r['sampling']=='all' and r['min_overlap']=='0.7']
    values=[float(r['percentile']) for r in group]
    ax.hlines(y,min(values),max(values),color='#235e72',linewidth=4)
    ax.plot(base,y,'o',color='#235e72',ms=6)
    ax.text(max(values)+2,y,f'{base:.1f}',va='center',fontsize=10)
ax.axvline(50,color='#777777',ls=':',lw=1,zorder=0)
ax.set(yticks=[0,1],yticklabels=['CrChR2','CrChR1'],ylim=(-.6,1.6),xlim=(0,100),xticks=[0,25,50,75,100],xlabel='Percentile of nearest other-species domain distance')
ax.tick_params(axis='y',length=0)
ax.spines[['top','right','left']].set_visible(False)
plt.rcParams['pdf.fonttype']=42
fig.savefig(out/'focal_divergence.pdf')
(out/'figure_receipt.json').write_text(json.dumps(dict(input=path.name,input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source_rows=len(rows))))
