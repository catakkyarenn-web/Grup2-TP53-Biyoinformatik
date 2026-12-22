from pathlib import Path
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from collections import Counter
root=Path(__file__).resolve().parents[1]
out=root/'results'
raw=pd.read_csv(root/'data/mutasyon/table 2.tsv',sep='\t',low_memory=False)
cons=pd.read_csv(root/'results/TP53_korunmusluk_393.csv')
assert list(cons.position)==list(range(1,394))
assert len(raw)==4225 and set(raw.Gene)=={'TP53'}
m=raw[raw['Mutation Type']=='Missense_Mutation'].copy()
p=m['Protein Change'].str.extract(r'^([ACDEFGHIKLMNPQRSTVWY])([0-9]+)([ACDEFGHIKLMNPQRSTVWY])$')
p.columns=['ref','position','alt']
p['position']=pd.to_numeric(p.position,errors='coerce')
ref=cons.set_index('position').reference_aa
valid=p.notna().all(axis=1)&p.position.between(1,393)&(p.ref==p.position.map(ref))&(p.ref!=p.alt)
assert m['Sample ID'].str.match(r'^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-').all()
v=m.loc[valid].copy().join(p.loc[valid]); v.position=v.position.astype(int)
v['patient']=v['Sample ID'].str[:12]
unique=v.drop_duplicates(['patient','position'])
variant=v.drop_duplicates(['patient','Protein Change'])
count=unique.groupby('position').size()
z=cons[['position','reference_aa','Clustal_filtered_entropy_bits','Clustal_filtered_conservation','Clustal_filtered_gap_or_unknown_pct','MAFFT_filtered_entropy_bits','MAFFT_filtered_conservation','MAFFT_filtered_gap_or_unknown_pct']].copy()
z['missense_row_count']=z.position.map(v.groupby('position').size()).fillna(0).astype(int)
z['unique_patient_position_count']=z.position.map(count).fillna(0).astype(int)
z['unique_patient_variant_count']=z.position.map(variant.groupby('position').size()).fillna(0).astype(int)
z['hotspot_requested']=z.position.isin([175,245,248,249,273,282])
z.to_csv(out/'TP53_korunmusluk_mutasyon_393.csv',index=False,encoding='utf-8-sig')
h=z[z.hotspot_requested]
h.to_csv(out/'TP53_hotspot_ozet.csv',index=False,encoding='utf-8-sig')
stats=[]
for method in ['Clustal','MAFFT']:
 for subset,mask in [('all393',z.position>0),('gap_le20',z[f'{method}_filtered_gap_or_unknown_pct']<=20)]:
  for metric in ['unique_patient_position_count','missense_row_count']:
   a=z.loc[mask]; r=spearmanr(a[f'{method}_filtered_conservation'],a[metric])
   stats.append(dict(method=method,subset=subset,metric=metric,n=len(a),rho=r.statistic,pvalue=r.pvalue))
pd.DataFrame(stats).to_csv(out/'TP53_spearman.csv',index=False,encoding='utf-8-sig')
flow=pd.DataFrame([('Ham kayıt',len(raw)),('TP53',int(raw.Gene.eq('TP53').sum())),('Missense',len(m)),('Pozisyon ve referans AA uyumlu',len(v)),('Tekil hasta–amino asit değişimi',len(variant)),('Tekil hasta–pozisyon',len(unique))],columns=['step','count'])
flow.to_csv(out/'mutasyon_filtre_akis.csv',index=False,encoding='utf-8-sig')
print(flow.to_string(index=False));print('unique patients missense',unique.patient.nunique(), 'observed positions',sum(z.unique_patient_position_count>0),'studies with records',raw['Study of Origin'].nunique());print(h.to_string(index=False));print(pd.DataFrame(stats).to_string(index=False))
print('top',z.nlargest(10,'unique_patient_position_count')[['position','reference_aa','unique_patient_position_count']].to_string(index=False))
# Graph: positions common, count primary. no patient identifiers exported.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
fig,axs=plt.subplots(2,1,figsize=(12,7),sharex=True,layout='constrained',height_ratios=[1,1.3])
x=z.position; y=z.unique_patient_position_count
axs[0].plot(x,z.MAFFT_filtered_conservation,color='#117c83',lw=1.3,label='MAFFT')
axs[0].plot(x,z.Clustal_filtered_conservation,color='#ba7c39',lw=.9,alpha=.75,label='Clustal Omega')
axs[0].set_ylabel('Korunmuşluk (0–1)');axs[0].set_ylim(0,1.06);axs[0].legend(loc='lower right',frameon=False)
a=axs[1];a.vlines(x,0,y,color='#809bab',lw=1);a.scatter(x[y>0],y[y>0],color='#426d84',s=13,zorder=3)
a.vlines(h.position,0,h.unique_patient_position_count,color='#c13f35',lw=2);a.scatter(h.position,h.unique_patient_position_count,color='#c13f35',s=31,zorder=4)
offset={175:(0,9),245:(-20,10),248:(-16,15),249:(15,8),273:(0,9),282:(15,5)}
for r in h.itertuples():
 a.annotate(f'{r.reference_aa}{r.position}: {r.unique_patient_position_count}',(r.position,r.unique_patient_position_count),xytext=offset[r.position],textcoords='offset points',ha='center',fontsize=8.5,color='#a12d28',arrowprops={'arrowstyle':'-','lw':.55,'color':'#aa5149'})
a.set_ylim(0,max(y)*1.25);a.set_ylabel('Tekil hasta–pozisyon sayısı');a.set_xlabel('İnsan p53 amino asit pozisyonu')
for ax in axs:ax.grid(axis='y',alpha=.18);ax.set_xlim(1,393);ax.spines[['top','right']].set_visible(False)
fig.suptitle('TP53 | Evrimsel korunmuşluk ve kanser missense mutasyonları',fontweight='bold',fontsize=17)
fig.savefig(out/'TP53_lollipop_korunmusluk.png',dpi=200)
fig.savefig(out/'TP53_lollipop_korunmusluk.pdf')
# Scatter: counts and C, log1p transformed only for visualization.
fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
ax.scatter(z.MAFFT_filtered_conservation,np.log1p(y),alpha=.55,s=19,color='#117c83')
ax.scatter(h.MAFFT_filtered_conservation,np.log1p(h.unique_patient_position_count),color='#c13f35',s=38)
rr=stats[4]
ax.set(xlabel='MAFFT korunmuşluk skoru',ylabel='ln(1 + tekil hasta–pozisyon sayısı)',title=f'Spearman: ρ={rr["rho"]:.3f} | 393 pozisyon')
ax.grid(alpha=.2);fig.savefig(out/'TP53_spearman_grafik.png',dpi=180)
