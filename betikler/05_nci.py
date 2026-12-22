from pathlib import Path
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1]; out=root/'results'
d=pd.read_csv(root/'data/mutasyon/TumorVariantDownload_r21.csv',low_memory=False)
c=pd.read_csv(root/'results/TP53_korunmusluk_mutasyon_393.csv')
ref=c.set_index('position').reference_aa
aa=dict(zip('Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val'.split(),'ARNDCQEGHILKMFPSTWYV'))
flow=[('R21 ham kayıt',len(d))]
x=d[d.Exclude_analysis==False].copy();flow.append(('NCI kalite işareti uygun',len(x)))
x=x[~x.Sample_source.isin(['cell-line','xenograft'])].copy();flow.append(('Hücre hattı ve ksenograft çıkarıldı',len(x)))
x=x[x.Effect=='missense'].copy();flow.append(('Missense',len(x)))
x['ref']=x.WT_AA.map(aa);x['alt']=x.Mutant_AA.map(aa);x['position']=pd.to_numeric(x.Codon_number,errors='coerce')
v=x[x.position.between(1,393)&x.ref.notna()&x.alt.notna()&(x.ref==x.position.map(ref))&(x.ref!=x.alt)].copy();flow.append(('Pozisyon ve amino asit doğrulandı',len(v)))
v.position=v.position.astype(int)
u=v.drop_duplicates(['Individual_ID','position']);flow.append(('Tekil NCI birey–pozisyon',len(u)))
c['NCI_missense_rows']=c.position.map(v.groupby('position').size()).fillna(0).astype(int)
c['NCI_unique_individual_position']=c.position.map(u.groupby('position').size()).fillna(0).astype(int)
c['cBioPortal_pct_of_person_position_events']=100*c.unique_patient_position_count/c.unique_patient_position_count.sum()
c['NCI_pct_of_person_position_events']=100*c.NCI_unique_individual_position/c.NCI_unique_individual_position.sum()
c.to_csv(out/'TP53_NCI_cBioPortal_393.csv',index=False,encoding='utf-8-sig')
h=c[c.hotspot_requested]
h.to_csv(out/'TP53_NCI_hotspot_karsilastirma.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(flow,columns=['step','count']).to_csv(out/'NCI_filtre_akis.csv',index=False,encoding='utf-8-sig')
print(flow);print('unique people',u.Individual_ID.nunique(),'positions',sum(c.NCI_unique_individual_position>0),'unrecorded sources kept',v.Sample_source.isna().sum())
print(h[['position','reference_aa','unique_patient_position_count','NCI_unique_individual_position','cBioPortal_pct_of_person_position_events','NCI_pct_of_person_position_events']].to_string(index=False))
stats=[]
for a,b in [('unique_patient_position_count','NCI_unique_individual_position'),('MAFFT_filtered_conservation','NCI_unique_individual_position'),('Clustal_filtered_conservation','NCI_unique_individual_position')]:
 r=spearmanr(c[a],c[b]);stats.append(dict(A=a,B=b,n=len(c),rho=r.statistic,pvalue=r.pvalue))
print(stats);pd.DataFrame(stats).to_csv(out/'NCI_korelasyon.csv',index=False,encoding='utf-8-sig')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11})
fig,ax=plt.subplots(figsize=(9.5,5.2),layout='constrained'); k=np.arange(len(h)); w=.36
for j,(key,label,col) in enumerate([('cBioPortal_pct_of_person_position_events','cBioPortal TCGA','#157a84'),('NCI_pct_of_person_position_events','NCI R21','#b65e34')]):
 v1=h[key]; bars=ax.bar(k+(j-.5)*w,v1,w,label=label,color=col); ax.bar_label(bars,labels=[f'{v:.1f}' for v in v1],padding=3,fontsize=9)
ax.set_xticks(k,[f'{r.reference_aa}{r.position}' for r in h.itertuples()]);ax.set_ylabel('Kaynak içindeki tekil kişi–pozisyon olaylarının %’si');ax.set_ylim(0,max(h.cBioPortal_pct_of_person_position_events.max(),h.NCI_pct_of_person_position_events.max())*1.25)
ax.set_title('TP53 sıcak noktaları iki veri kaynağında',fontweight='bold');ax.legend(frameon=False);ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
fig.savefig(out/'TP53_NCI_karsilastirma.png',dpi=200)
