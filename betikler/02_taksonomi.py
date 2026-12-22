from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from collections import Counter
root=Path(__file__).resolve().parents[1]
out=root/'results'
d=pd.read_csv(root/'results/BLAST_filtre_kontrol.csv')
groups={
'Memeliler': ['Homo sapiens','Mus musculus','Rattus norvegicus','Macaca fascicularis','Chlorocebus aethiops','Tupaia belangeri','Marmota monax','Oryctolagus cuniculus','Delphinapterus leucas','Cavia porcellus','Mesocricetus auratus','Sus scrofa','Cricetulus griseus','Canis lupus familiaris','Bos indicus','Ovis aries','Felis catus','Otospermophilus beecheyi','Equus caballus','Equus asinus'],
'Kuşlar': ['Gallus gallus'],
'Amfibiler': ['Xenopus laevis'],
'Balıklar': ['Oncorhynchus mykiss','Barbus barbus','Danio rerio','Ictalurus punctatus','Xiphophorus hellerii','Xiphophorus maculatus','Tetraodon miurus','Oryzias latipes','Platichthys flesus']}
lookup={s:g for g,l in groups.items() for s in l}
d['taxonomic_group']=d['species'].map(lookup)
assert d.taxonomic_group.notna().all()
assert len(d)==46
d.to_csv(out/'BLAST_taksonomik_tum_kayitlar.csv',index=False,encoding='utf-8-sig')
kept=d[d.decision=='retain'].copy()
assert len(kept)==26 and kept.species.nunique()==26
kept.to_csv(out/'TP53_taksonomik_metadata.csv',index=False,encoding='utf-8-sig')
summary=pd.crosstab(d.taxonomic_group,d.database)
summary['Temiz p53']=kept.taxonomic_group.value_counts()
summary=summary.reindex(['Memeliler','Kuşlar','Amfibiler','Balıklar','Sürüngenler','Omurgasızlar']).fillna(0).astype(int)
summary.to_csv(out/'taksonomik_ozet.csv',encoding='utf-8-sig')
print(summary)
print(pd.crosstab(d.database,d.family))
# 0 is a reported display value, not mathematically zero: explicitly separate on a broken/categorical strip.
colors={'Memeliler':'#0072B2','Kuşlar':'#D55E00','Amfibiler':'#009E73','Balıklar':'#CC79A7'}
markers={'p53':'o','p63':'s','p73':'^'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11})
fig=plt.figure(figsize=(11,7.2),facecolor='white')
gs=fig.add_gridspec(2,2,height_ratios=[1,5],hspace=.09,wspace=.11,left=.12,right=.97,top=.83,bottom=.29)
for i,db in enumerate(['RefSeq','Swiss-Prot']):
    top=fig.add_subplot(gs[0,i])
    ax=fig.add_subplot(gs[1,i],sharex=top)
    a=d[d.database==db]
    for (group,fam),b in a.groupby(['taxonomic_group','family']):
        nz=b[b.evalue>0]; z=b[b.evalue==0]
        ax.scatter(nz.identity_pct,-np.log10(nz.evalue),c=colors[group],marker=markers[fam],s=66,edgecolor='white',linewidth=.5,alpha=.87)
        top.scatter(z.identity_pct,np.zeros(len(z)),c=colors[group],marker=markers[fam],s=66,edgecolor='white',linewidth=.5,alpha=.87)
    top.set_ylim(-1,1);top.set_yticks([0],['0,0*']);top.tick_params(axis='x',bottom=False,labelbottom=False)
    top.set_title(f'{db}  |  n={len(a)}',fontweight='bold',pad=9)
    top.spines[['right','top']].set_visible(False)
    ax.spines[['right','top']].set_visible(False)
    ax.set_ylim(72,160);ax.set_xlim(39,102);ax.grid(alpha=.2)
    ax.set_xlabel('Amino asit özdeşliği (%)')
    if i==0: ax.set_ylabel('−log₁₀(E-değeri)');top.set_ylabel('Bildirilen E')
    else: ax.tick_params(labelleft=False);top.tick_params(labelleft=False)
    top.text(.98,.82,f'0,0: {sum(a.evalue==0)} kayıt',transform=top.transAxes,ha='right',va='center',fontsize=9,color='#555')
fig.suptitle('BLAST eşleşmeleri: E-değeri ve özdeşlik',x=.12,y=.96,ha='left',fontsize=19,fontweight='bold')
fig.text(.12,.9,'46 ham kayıt • Renk: taksonomik grup • İşaret: protein ailesi',fontsize=11,color='#454545')
handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor=c,markeredgecolor='none',label=g,markersize=9) for g,c in colors.items()]
handles += [Line2D([0],[0],marker=m,color='none',markerfacecolor='#555',markeredgecolor='none',label=f,markersize=9) for f,m in markers.items()]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.54,.105),ncol=4,frameon=False)
fig.text(.12,.055,'* BLAST çıktısındaki E=0,0 değerleri logaritma alınamadığı için ayrı şeritte gösterildi. Noktalar örtüşebilir.',fontsize=9,color='#555')
fig.savefig(out/'BLAST_Edegeri_ozdeslik.png',dpi=200)
fig.savefig(out/'BLAST_Edegeri_ozdeslik.pdf')
print('zero per db:',d.groupby('database').evalue.apply(lambda s:(s==0).sum()).to_dict())
