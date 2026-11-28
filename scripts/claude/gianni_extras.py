import numpy as np, pandas as pd, os
from scipy import stats
H=os.environ['HOME']; HD=H+'/mnt/Helical'
genes=pd.read_csv('genes.csv'); sym=genes.iloc[:,0].astype(str).values
# ---- 1. pooled donor baseline (Gianni-style): sum all focus cells per donor, Welch t, Discovery, rank |t|
X=np.load('pb_group.npy'); M=pd.read_csv('pb_group_meta.csv')
don=M.individual_id.unique(); D=np.zeros((len(don),X.shape[1])); idx={d:i for i,d in enumerate(don)}
for i,r in M.iterrows(): D[idx[r.individual_id]]+=X[i]
dm=M.drop_duplicates('individual_id').set_index('individual_id').loc[don]
L=np.log1p(D/D.sum(1,keepdims=True)*1e6)
det=(D>0).mean(0)>=0.10
def welch(coh):
    k=(dm.cohort==coh).values; a=L[k&(dm.condition=='CD_inflamed').values]; b=L[k&(dm.condition=='Healthy').values]
    return stats.ttest_ind(a,b,equal_var=False)[0]
td,tr=welch('Discovery'),welch('Replication')
base=pd.DataFrame({'gene':sym,'t_disc':td,'t_repl':tr})[det].dropna()
base=base[~base.gene.str.endswith('-1')].assign(score=lambda x:x.t_disc.abs()).sort_values('score',ascending=False).drop_duplicates('gene')
base_top=base.head(100).gene.tolist()
pd.DataFrame({'rank':range(1,101),'gene':base_top}).to_csv(HD+'/submission/baseline_pooled_top100.csv',index=False)
# ---- 2. compare ours vs baseline against the evidence list (proxy for hit recovery)
ev=pd.read_csv(HD+'/evidence/ibd_outside_evidence.csv')
ours=pd.read_csv(HD+'/submission/attempt1_top100.csv').gene.tolist()
def ndcg(lst,hits):
    g=[1/np.log2(i+2) for i,x in enumerate(lst) if x in hits]; ideal=sum(1/np.log2(i+2) for i in range(min(len(hits),len(lst)))); return sum(g)/ideal
t1=set(ev[ev.tier==1].gene); allev=set(ev.gene)
print('PROXY (evidence list, circular for ours): baseline hits',len(set(base_top)&allev),'tier1',len(set(base_top)&t1),'| ours',len(set(ours)&allev),'tier1',len(set(ours)&t1))
print('baseline top30:',', '.join(base_top[:30]))
print('baseline replicating in direction:',int((np.sign(base.head(100).t_disc)==np.sign(base.head(100).t_repl)).sum()),'/100')
# ---- 3. held-out replication of OUR per-cell-type DE: fit Discovery only, test Replication
for f in ['group_Fibroblasts','group_Macrophages','label_Macrophages_ITGA4+']:
    d=pd.read_csv(f'{HD}/de/{f}.csv')
    top=d.sort_values('t_infl_Discovery',ascending=False).head(200)
    rep=((top.t_infl_Replication>2)).mean()
    print(f'{f}: Discovery top200 up -> {rep*100:.0f}% have t>2 in Replication; corr all genes r={np.corrcoef(d.t_infl_Discovery,d.t_infl_Replication)[0,1]:.2f}')
# ---- 4. paper genes from Gianni's script
paper=["ITGA4","JAK2","STAT1","STAT2","STAT3","NOD2","OSM","OSMR","PTPN1","PTPN2","LRRK2","PTAFR","CD163","SOD2","S100A8","S100A9","CXCL9","CXCL10","CCL3","CCL4","RNF186","HNF4A","PDLIM5","COL1A1","FAP","PDPN"]
full=pd.read_csv(HD+'/ranking_full.csv',index_col=0); full['rk']=np.arange(1,len(full)+1)
fib=pd.read_csv(HD+'/de/group_Fibroblasts.csv').drop_duplicates('gene').set_index('gene'); mac=pd.read_csv(HD+'/de/group_Macrophages.csv').drop_duplicates('gene').set_index('gene')
rows=[]
for g in paper:
    f_=fib.loc[g] if g in fib.index else None; m_=mac.loc[g] if g in mac.index else None
    rows.append((g,int(full.rk.get(g,-1)),None if f_ is None else round(f_.lfc_infl,2),None if f_ is None else f"{f_.fdr_infl:.0e}",None if m_ is None else round(m_.lfc_infl,2),None if m_ is None else f"{m_.fdr_infl:.0e}",None if m_ is None else bool(m_.replicates)))
print(pd.DataFrame(rows,columns=['gene','our_rank','fib_lfc','fib_fdr','mac_lfc','mac_fdr','mac_rep']).to_string(index=False))
# ---- 5. -1 suffix check
print('suffix -1 in our top100:',[g for g in ours if g.endswith('-1')])
