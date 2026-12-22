from pathlib import Path
import csv,re,math
from collections import Counter,defaultdict
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[1]
I=ROOT/'data/blast'; O=ROOT/'results'
AA=set('ACDEFGHIKLMNPQRSTVWY')
def fasta(path):
    d={}
    for r in path.read_text().split('>')[1:]:
        h,*lines=r.splitlines(); d[h.split()[0]]=(h,''.join(lines).replace(' ','').upper())
    return d
def clustal(path):
    d=defaultdict(str)
    for l in path.read_text().splitlines()[1:]:
        if l and not l[0].isspace():
            a=l.split(); d[a[0]]+=a[1].upper()
    return dict(d)
def family(h):
    n=h.split('RecName: Full=')[-1].split(';')[0].lower()
    if 'cellular tumor antigen p53' in n: return 'p53'
    if 'tumor protein p73' in n: return 'p73'
    if 'tumor protein 63' in n: return 'p63'
    return 'other'
rows=[]; seqs={}
for db,cf,ff in [('RefSeq','Refseq.csv','Fasta refseq .txt'),('Swiss-Prot','Swiss .csv','Fasta swiss .txt')]:
    f=fasta(I/ff); seqs.update({k:v[1] for k,v in f.items()})
    with (I/cf).open() as file:
        for r in csv.reader(file):
            if not r: continue
            q,acc,ident,aln,mm,gaps,qs,qe,ss,se,e,bits,last=r
            h,s=f[acc]; sp=re.findall(r'\[([^\]]+)\]',h)[-1]
            cov=(abs(int(qe)-int(qs))+1)/393*100
            fam=family(h)
            partial=bool(re.search(r'partial|fragment|hypothetical',h,re.I)) or acc in {'Q64662.1','P79892.2','Q29480.1'}
            # three strongly truncated records: 315, 280, 207 aa; query and subject intervals indicate missing termini
            reasons=[]
            if float(e)>1e-10: reasons.append('E-değeri')
            if float(ident)<30: reasons.append('Özdeşlik')
            if cov<70: reasons.append('Kapsam')
            if fam!='p53': reasons.append('p53 değil')
            if partial: reasons.append('Parça / eksik uç şüphesi')
            rows.append(dict(database=db,accession=acc,species=sp,family=fam,sequence_length=len(s),identity_pct=float(ident),alignment_length=int(aln),query_start=int(qs),query_end=int(qe),query_span_pct=cov,evalue=float(e),bitscore=float(bits),unlabelled_field_13=float(last),partial_suspected=partial,filter_reason='; '.join(reasons),header=h))
    assert set(f)=={r['accession'] for r in rows if r['database']==db}
d=pd.DataFrame(rows)
d['decision']=np.where(d.filter_reason=='','retain','exclude')
# prefer Swiss human canonical and records used in supplied alignments, for duplicate species
for sp,g in d[d.decision=='retain'].groupby('species'):
    if len(g)>1:
        keep=g.sort_values(['bitscore','database'],ascending=False).index[0]
        for ix in g.index:
            if ix!=keep:
                d.loc[ix,['decision','filter_reason']]=['exclude','Tür tekrarı (Swiss-Prot tercih edildi)']
d.to_csv(O/'BLAST_filtre_kontrol.csv',index=False,encoding='utf-8-sig')
keep=set(d.loc[d.decision=='retain','accession'])
raw=fasta(I/'Fasta swiss .txt')
def write_fasta(name,ids,data):
    with (O/name).open('w') as f:
        for k in ids:
            h,s=data[k];f.write('>'+h+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
write_fasta('TP53_filtrelenmis.fasta', [k for k in raw if k in keep],raw)
A={'Clustal':clustal(next((ROOT/'data/alignments').glob('TP53_Clustal*'))),'MAFFT':{k:s for k,(h,s) in fasta(next((ROOT/'data/alignments').glob('mafft*'))).items()}}
def calc(a,ids):
    ref=a['P04637.4']; result=[]; p=0
    for j,aa in enumerate(ref):
        if aa=='-': continue
        p+=1
        cnt=Counter(a[k][j] for k in ids if a[k][j] in AA)
        n=sum(cnt.values()); H=-sum((v/n)*math.log2(v/n) for v in cnt.values()) if n else float('nan')
        result.append(dict(position=p,reference_aa=aa,column=j+1,n=n,gap_or_unknown_pct=100*(1-n/len(ids)),entropy_bits=H,conservation=1-H/math.log2(20),reference_identity_pct=100*cnt[aa]/n,observed=';'.join(f'{k}:{v}' for k,v in sorted(cnt.items()))))
    return pd.DataFrame(result)
tables={}; quality=[]
for name,a in A.items():
    assert len(set(map(len,a.values())))==1
    assert set(a)=={k for k,(h,s) in raw.items() if family(h)=='p53'}
    mismatches=[k for k,s in a.items() if s.replace('-','')!=seqs[k]]
    assert not mismatches, mismatches
    assert keep<=set(a)
    for kind,ids in [('all31',list(a)),('filtered',sorted(keep))]:
        t=calc(a,ids); tables[name,kind]=t
        quality.append(dict(method=name,dataset=kind,n_sequences=len(ids),original_columns=len(next(iter(a.values()))),columns_without_all_gap=sum(any(a[k][j]!='-' for k in ids) for j in range(len(next(iter(a.values()))))),reference_positions=len(t),mean_entropy=t.entropy_bits.mean(),invariant_positions=int((t.entropy_bits.abs()<1e-10).sum()),positions_gap_gt20=int((t.gap_or_unknown_pct>20).sum()),mean_conservation=t.conservation.mean(),sequence_mismatch=len(mismatches)))
        if kind=='filtered':
            idx=[j for j in range(len(next(iter(a.values())))) if any(a[k][j]!='-' for k in ids)]
            write_fasta(name+'_filtrelenmis_hizalama.fasta',ids,{k:(k,''.join(a[k][j] for j in idx)) for k in ids})
out=tables['Clustal','filtered'][['position','reference_aa']].copy()
for (m,k),t in tables.items():
    for c in t.columns[2:]:out[f'{m}_{k}_{c}']=t[c]
out.to_csv(O/'TP53_korunmusluk_393.csv',index=False,encoding='utf-8-sig')
q=pd.DataFrame(quality); q.to_csv(O/'hizalama_kalite.csv',index=False,encoding='utf-8-sig')
print(d.groupby(['database','family']).size());print(d.groupby(['database','decision']).size())
print(d.loc[d.family=='p53',['accession','species','sequence_length','query_span_pct','decision','filter_reason']].to_string(index=False))
print(q.to_string(index=False))
for k in ['all31','filtered']:
    x=tables['Clustal',k];y=tables['MAFFT',k]
    print(k,'rho',spearmanr(x.entropy_bits,y.entropy_bits), 'exact',np.isclose(x.entropy_bits,y.entropy_bits).sum(),'both invariant',((x.entropy_bits.abs()<1e-10)&(y.entropy_bits.abs()<1e-10)).sum())
print('hotspots',out.loc[out.position.isin([175,245,248,249,273,282]),['position','reference_aa','Clustal_filtered_entropy_bits','MAFFT_filtered_entropy_bits','Clustal_filtered_n','MAFFT_filtered_n']].to_string(index=False))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
fig,axs=plt.subplots(3,1,figsize=(11,8),sharex=True,layout='constrained')
for m,color in [('Clustal','#157a84'),('MAFFT','#b65e34')]:
    t=tables[m,'filtered'];axs[0].plot(t.position,t.entropy_bits,label=m,color=color,lw=1,alpha=.85);axs[1].plot(t.position,t.conservation,label=m,color=color,lw=1,alpha=.85);axs[2].plot(t.position,t.gap_or_unknown_pct,label=m,color=color,lw=1,alpha=.85)
for ax,lab in zip(axs,['Shannon entropisi (bit)','Korunmuşluk (0–1)','Boşluk / belirsiz (%)']):
    ax.set_ylabel(lab);ax.grid(alpha=.2);ax.set_xlim(1,393)
axs[0].legend(loc='upper right');axs[2].set_xlabel('İnsan p53 amino asit pozisyonu (P04637.4)')
fig.suptitle(f'p53 | Filtrelenmiş alt küme (n={len(keep)}), mevcut hizalamalardan',fontweight='bold')
fig.savefig(O/'TP53_korunmusluk_grafikleri.png',dpi=180)
