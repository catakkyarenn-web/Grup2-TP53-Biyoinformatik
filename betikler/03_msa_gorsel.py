from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
root=Path(__file__).resolve().parents[1]
meta=pd.read_csv(root/'results/TP53_taksonomik_metadata.csv').set_index('accession')
a={r.splitlines()[0].split()[0]:''.join(r.splitlines()[1:]) for r in (root/'results/MAFFT_filtrelenmis_hizalama.fasta').read_text().split('>')[1:]}
ref='P04637.4'; assert len(a)==26 and set(a)==set(meta.index)
order=[ref]+sorted([k for k in a if k!=ref],key=lambda k: (meta.loc[k,'taxonomic_group'],meta.loc[k,'species']))
pos={}; p=0
for i,c in enumerate(a[ref]):
 if c!='-': p+=1;pos[i]=p
assert p==393
cols=list(range(next(i for i,v in pos.items() if v==240),next(i for i,v in pos.items() if v==285)+1))
fig,ax=plt.subplots(figsize=(15,9.6))
fig.subplots_adjust(left=.27,right=.985,top=.82,bottom=.11)
for y,k in enumerate(order):
 for x,j in enumerate(cols):
  c=a[k][j]; r=a[ref][j]
  color='#e5e7eb' if c=='-' else '#a8d8bd' if c==r else '#f5d3a2'
  ax.add_patch(Rectangle((x-.5,y-.5),1,1,facecolor=color,edgecolor='white',linewidth=.35))
  ax.text(x,y,c,ha='center',va='center',fontsize=8.3,family='monospace',color='#172b2d')
labels=[meta.loc[k,'species']+'  |  '+k for k in order]
ax.set_yticks(range(len(order)),labels,fontsize=9)
ticks=[(x,pos[j]) for x,j in enumerate(cols) if j in pos and (pos[j]%5==0 or pos[j] in [248,249,273,282])]
ax.set_xticks([x for x,p in ticks],[str(p) for x,p in ticks],rotation=90,fontsize=8.5)
ax.xaxis.tick_top()
ax.tick_params(axis='both',length=0,pad=6)
ax.set_xlim(-.5,len(cols)-.5);ax.set_ylim(len(order)-.5,-.5)
for sp in ax.spines.values():sp.set_visible(False)
fig.text(.035,.945,'p53 çoklu dizi hizalaması | MAFFT',fontsize=21,fontweight='bold')
fig.text(.035,.90,'26 organizma • İnsan p53 pozisyonları 240–285 • Mevcut filtrelenmiş hizalama',fontsize=11,color='#475569')
fig.legend(handles=[Patch(color='#a8d8bd',label='İnsan dizisiyle aynı'),Patch(color='#f5d3a2',label='İnsan dizisinden farklı'),Patch(color='#e5e7eb',label='Boşluk')],loc='lower center',bbox_to_anchor=(.63,.048),ncol=3,frameon=False,fontsize=10)
fig.text(.035,.022,'Python / Matplotlib ile gerçek MAFFT hizalamasından oluşturuldu; Jalview çıktısı değildir.',fontsize=9,color='#475569')
fig.savefig(root/'results/TP53_MSA_gorsel.png',dpi=180)
