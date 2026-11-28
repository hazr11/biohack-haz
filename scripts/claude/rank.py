import numpy as np, pandas as pd, os
from scipy import stats
H=os.environ['HOME']; HD=H+'/mnt/Helical'
genes=pd.read_csv(H+'/work/genes.csv'); sym=genes.iloc[:,0].astype(str).values; ens=genes.gene_ids.values
X=np.load(H+'/work/pb_label.npy'); M=pd.read_csv(H+'/work/pb_label_meta.csv')
L=np.log2(X/X.sum(1,keepdims=True)*1e6+1)
# --- disease-state markers: paired within CD_inflamed donors vs CD163-lo macrophages
ref='Macrophages CD163-lo'; states=['Monocytes S100A8/9+','Macrophages CCL3/4+ CXCL9/10+','Macrophages ITGA4+']
st={}
for s in states:
    m=M[(M.condition=='CD_inflamed')&(M.n_cells>=10)]
    don=sorted(set(m[m.celltype==s].individual_id)&set(m[m.celltype==ref].individual_id))
    ia=[M.index[(M.individual_id==d)&(M.celltype==s)][0] for d in don]; ib=[M.index[(M.individual_id==d)&(M.celltype==ref)][0] for d in don]
    diff=L[ia]-L[ib]; t=diff.mean(0)/(diff.std(0,ddof=1)/np.sqrt(len(don))+1e-9)
    expr=(L[ia]>1).mean(0)>=0.5
    st[s]=pd.Series(np.where(expr,t,0),index=sym); print(s,'donors',len(don))
state_t=pd.concat(st,axis=1).max(1)
# --- DE scores
D=HD+'/de/'
def load(f): return pd.read_csv(D+f).drop_duplicates('gene').set_index('gene')
fib=load('group_Fibroblasts.csv'); mac=load('group_Macrophages.csv')
subs=[load(f'label_Macrophages_{x}.csv') for x in ['CD163-hi','CD163-lo','ITGA4+']]
# contamination guard: fibroblast signal only counts if gene is not immune-restricted
Xg=np.load(H+'/work/pb_group.npy'); Mg=pd.read_csv(H+'/work/pb_group_meta.csv')
Lg=np.log2(Xg/Xg.sum(1,keepdims=True)*1e6+1)
hf=Lg[((Mg.celltype=='Fibroblasts')&(Mg.condition=='Healthy')).values].mean(0)
hm=Lg[((Mg.celltype=='Macrophages')&(Mg.condition=='Healthy')).values].mean(0)
immune_only=pd.Series((hm-hf)>2.0,index=sym)
def contam(ct,marker):
    k=(Mg.celltype==ct).values; Y=Lg[k]; ix=list(sym).index(marker)
    c=np.array([np.corrcoef(Y[:,j],Y[:,ix])[0,1] if Y[:,j].std()>0 else 0 for j in range(Y.shape[1])])
    base=Lg[((Mg.celltype==ct)&(Mg.condition=='Healthy')).values].mean(0)
    return pd.Series((c>0.5)&(base<1.5),index=sym)
fib_contam=contam('Fibroblasts','PTPRC'); mac_contam=contam('Macrophages','CD3E')
print('fib contam genes',fib_contam.sum(),'mac contam genes',mac_contam.sum())
def sc(d,rep=True):
    ok=(d.fdr_infl<0.05)&(d.lfc_infl>0.25)
    if rep and 'replicates' in d: ok&=d.replicates.astype(bool)
    return (d.t_infl.clip(lower=0)*ok)
fs=sc(fib); fs[(immune_only|fib_contam).groupby(level=0).max().reindex(fs.index).fillna(False).values]=0
ms=pd.concat([sc(mac)]+[sc(s) for s in subs],axis=1).max(1); ms[mac_contam.groupby(level=0).max().reindex(ms.index).fillna(False).values]=0
U=pd.Index(sym).unique()
data=pd.DataFrame(index=U)
data['fib_t']=fs.reindex(U).fillna(0); data['mac_t']=ms.reindex(U).fillna(0); data['state_t']=state_t.groupby(level=0).max().reindex(U).fillna(0).clip(lower=0)
data['fib_lfc']=fib.lfc_infl.reindex(U); data['mac_lfc']=mac.lfc_infl.reindex(U)
pct=lambda s: s.rank(pct=True)*(s>0)
data['data_score']=np.maximum.reduce([pct(data.fib_t),pct(data.mac_t),0.8*pct(data.state_t)])
data['n_ct']=(data[['fib_t','mac_t','state_t']]>0).sum(1)
data['data_score']+=0.05*(data.n_ct-1).clip(lower=0)
# --- filters
ban=r'^(CD52$|CD69$|IL21R$|TNFRSF18$|TNFRSF4$|IL2RB$|IL2RG$|CD7$|KLRB1|IL32$|CTLA4$|ICOS$|TIGIT$|PDCD1$|CD27$|CD28$|CD2$|CD3|CD247|CD96|CD8|GZM|NKG7|TRAC|TRBC|TRGC|TRDC|MS4A1|CD79|CCR7|GPR174|CD5$|CD6$|LCK|ZAP70|ITK|SH2D1A|THEMIS|RPL|RPS|MRPL|MRPS|MT-|IGH|IGK|IGL|IGJ|JCHAIN|HSP|HSPA|DNAJ|HLA-|MALAT1|NEAT1|FOS|FOSB|JUN|JUNB|EGR1|IER|DUSP1|ACTB|ACTG1|GAPDH|B2M|TMSB|EEF|EIF|UBB|UBC|PPIA|FTL|FTH1|TPT1|H3F|HIST|LINC|AC\d|AL\d|AP\d|MIR|SNHG)|-AS\d|\.\d|-1$'
keep=~data.index.str.contains(ban)
data=data[keep]
# --- druggability heuristic (families with established modalities)
drug=r'^(IL\d|IL\d+R|CXCL|CCL|CCR|CXCR|TNF|JAK|TYK|STAT3|ITG|FCGR|TLR|NLRP|MMP|ADAM|PDE|S1PR|CD\d|SLAMF|TREM|CSF|OSM|LIF|TGFB|PTGER|PTGS|ICAM|VCAM|SELE|SELP|MADCAM|LRRK|RIPK|IRAK|BTK|SYK|PIK3|MAPK|CASP1|IDO1|ACOD1|NAMPT|EREG|AREG|HBEGF|TIMP|SERPIN|C3AR|C5AR|FPR|GPR|P2R|ADORA|SLC7A11|SLC2A|HIF1A|TNFSF|TNFRSF|IFNG|EGFR|PDGFR|FAP|LOX|CHI3L1|SPP1|CD274|PDCD1LG2|NOS2|ALOX|LTB4R|KIT|FLT|KDR|NOTCH|DLL|JAG|WNT|FZD)'
data['druggable']=data.index.str.match(drug).astype(float)
ev=pd.read_csv(HD+'/evidence/ibd_outside_evidence.csv').drop_duplicates('gene').set_index('gene')
data=data.join(ev[['mechanism','tier','drug_status','genetic','source']],how='outer')
data['data_score']=data.data_score.fillna(0)
appr=(data.tier==1)&data.drug_status.astype(str).str.contains('approved')
data.loc[appr,'data_score']=data.loc[appr,'data_score'].clip(lower=0.7); data['druggable']=data.druggable.fillna(0)
data.loc[data.tier.notna(),'druggable']=np.maximum(data.loc[data.tier.notna(),'druggable'],(data.drug_status.notna()).astype(float))
evs=data.tier.map({1:1.0,2:0.7,3:0.4}).fillna(0)
evs+=0.15*data.drug_status.astype(str).str.contains('approved|P3').astype(float)
data['evidence_score']=evs
ms_=pd.read_csv(HD+'/results_model_state_genes.csv',index_col=0)[['Fibroblasts','Macrophages','Monocytes']]
# contamination guard applies to the model signal too
ms_.loc[ms_.index.isin(fib_contam[fib_contam].index)|ms_.index.isin(immune_only[immune_only].index),'Fibroblasts']=0
mt=ms_.clip(lower=0).max(1); mt=mt[mt>3]
data['model_t']=mt.reindex(data.index).fillna(0)
data['model_score']=data.model_t.rank(pct=True)*(data.model_t>0)
data['score']=0.35*data.data_score+0.10*data.model_score+0.45*data.evidence_score+0.10*data.druggable
# evidence genes absent from our cells keep their evidence score (clinical/genetic targets)
data=data.sort_values('score',ascending=False)
data['mechanism']=data.mechanism.fillna(pd.Series(np.where(data.fib_t.fillna(0)>0,'data-driven: fibroblast','data-driven: myeloid'),index=data.index))
data.to_csv(HD+'/ranking_full.csv')
top=data.head(100).copy(); top['rank']=np.arange(1,101)
print(top[['rank','score','data_score','evidence_score','druggable','mechanism']].to_string())
print(top.mechanism.value_counts().to_string())
