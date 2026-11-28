import numpy as np, pandas as pd, os
from scipy import stats
H=os.environ['HOME']; genes=pd.read_csv(H+'/work/genes.csv')
sym=genes.iloc[:,0].astype(str).values; ens=genes['gene_ids'].astype(str).values
def bh(p):
    p=np.asarray(p); o=np.argsort(p); r=np.empty_like(o); r[o]=np.arange(1,len(p)+1)
    q=p*len(p)/r; q2=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty_like(q); out[o]=np.minimum(q2,1); return out
def fit(Y,D,cols):
    beta,_,_,_=np.linalg.lstsq(D,Y,rcond=None); res=Y-D@beta; df=D.shape[0]-D.shape[1]
    s2=(res**2).sum(0)/df; XtXi=np.linalg.inv(D.T@D); r={}
    for c in cols:
        j=D.columns.get_loc(c) if hasattr(D,'columns') else c
        se=np.sqrt(s2*XtXi[j,j]); t=beta[j]/se; r[c]=(beta[j],t,2*stats.t.sf(np.abs(t),df))
    return r
os.makedirs(H+'/mnt/Helical/de',exist_ok=True); summ=[]
for level in ['group','label']:
    X=np.load(f'{H}/work/pb_{level}.npy'); M=pd.read_csv(f'{H}/work/pb_{level}_meta.csv')
    for ct in M.celltype.unique():
        k=(M.celltype==ct)&(M.n_cells>=10); m=M[k].reset_index(drop=True); Y=X[k.values]
        nc=m.condition.value_counts().to_dict()
        if nc.get('CD_inflamed',0)<8 or nc.get('Healthy',0)<8: summ.append((level,ct,nc,'skipped')); continue
        cpm=Y/Y.sum(1,keepdims=True)*1e6; keepg=((cpm>=1).mean(0)>=0.25)
        L=np.log2(cpm[:,keepg]+1)
        def design(mm):
            D=pd.DataFrame({'icpt':1.0,'infl':(mm.condition=='CD_inflamed')*1.0,'uninfl':(mm.condition=='CD_uninflamed')*1.0,
                            'male':(mm.sex=='male')*1.0},index=mm.index)
            if mm.cohort.nunique()>1: D['repl']=(mm.cohort=='Replication')*1.0
            return D.loc[:,D.std()>0].assign(icpt=1.0)
        D=design(m); cols=[c for c in ['infl','uninfl'] if c in D]
        r=fit(L,D.values,[D.columns.get_loc(c) for c in cols]); r=dict(zip(cols,r.values()))
        df=pd.DataFrame({'gene':sym[keepg],'ensembl':ens[keepg],'mean_log2cpm':L.mean(0)})
        for c in cols: df[f'lfc_{c}'],df[f't_{c}'],df[f'p_{c}']=r[c]; df[f'fdr_{c}']=bh(r[c][2])
        for coh in ['Discovery','Replication']:
            mm=m[m.cohort==coh]
            if (mm.condition=='CD_inflamed').sum()>=4 and (mm.condition=='Healthy').sum()>=4:
                Dc=design(mm); rr=fit(L[mm.index.values],Dc.values,[Dc.columns.get_loc('infl')])
                df[f'lfc_infl_{coh}'],df[f't_infl_{coh}']=list(rr.values())[0][:2]
        rep=np.nan
        if 't_infl_Discovery' in df and 't_infl_Replication' in df:
            sig=df.fdr_infl<0.05; rep=np.corrcoef(df.t_infl_Discovery[sig],df.t_infl_Replication[sig])[0,1] if sig.sum()>10 else np.nan
            df['replicates']=(np.sign(df.t_infl_Discovery)==np.sign(df.t_infl_Replication))&(df.t_infl_Discovery.abs()>2)&(df.t_infl_Replication.abs()>2)
        df=df.sort_values('t_infl',ascending=False)
        df.to_csv(f"{H}/mnt/Helical/de/{level}_{ct.replace('/','-').replace(' ','_')}.csv",index=False)
        summ.append((level,ct,nc,f"genes={keepg.sum()} up_FDR5={(df.fdr_infl<.05)&(df.lfc_infl>0)}".split(' up')[0]+f" up={int(((df.fdr_infl<.05)&(df.lfc_infl>0)).sum())} down={int(((df.fdr_infl<.05)&(df.lfc_infl<0)).sum())} uninfl_sig={int((df.get('fdr_uninfl',pd.Series([1]))<.05).sum())} repl_r={rep:.2f} repl_genes={int(df.get('replicates',pd.Series([0])).sum())}"))
for s in summ: print(*s)
