import numpy as np, pandas as pd, h5py, os, scipy.sparse as sp
from anndata.io import read_elem
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.decomposition import PCA
H=os.environ['HOME']; HD=H+'/mnt/Helical'
E=np.load(HD+'/helical_results/gf-12L-38M-i4096_ibd_condition_v1.npy'); print('emb',E.shape,E.dtype)
f=h5py.File(HD+'/IBDverse_TI_fib_mac_mono.h5ad','r'); obs=read_elem(f['obs']).reset_index(drop=True)
assert len(obs)==E.shape[0]
obs['group']=obs.label.astype(str).str.split(' ').str[0]
y=(obs.condition=='CD_inflamed').values.astype(int)
keep=obs.condition.isin(['CD_inflamed','Healthy']).values
Z=PCA(50,random_state=0).fit_transform(E)
score=np.full(len(obs),np.nan); rep=[]
# cross-cohort: train on one cohort, predict the other (donors never shared)
for tr,te in [('Discovery','Replication'),('Replication','Discovery')]:
    a=keep&(obs.cohort==tr).values; b=(obs.cohort==te).values
    clf=LogisticRegression(max_iter=2000,C=0.1,class_weight='balanced').fit(Z[a],y[a])
    score[b]=clf.predict_proba(Z[b])[:,1]
    bb=b&keep
    for g in ['Fibroblasts','Macrophages','Monocytes']:
        m=bb&(obs.group==g).values
        if len(set(y[m]))==2:
            # donor-level AUROC: mean score per donor
            d=pd.DataFrame({'d':obs.individual_id[m].astype(str).values,'s':score[m],'y':y[m]}).groupby('d').mean()
            rep.append((te,g,round(roc_auc_score(y[m],score[m]),3),round(roc_auc_score(d.y,d.s),3),len(d)))
print(pd.DataFrame(rep,columns=['test_cohort','group','cell_AUROC','donor_AUROC','donors']).to_string(index=False))
obs['dscore']=score
# model-defined disease state: within CD_inflamed donors, top vs bottom tertile of score per group
obs['state']=''
for g in ['Fibroblasts','Macrophages','Monocytes']:
    m=(obs.condition=='CD_inflamed')&(obs.group==g)
    pct=obs.loc[m].groupby(obs.loc[m,'individual_id'].astype(str)).dscore.rank(pct=True); q=pd.Series(np.where(pct<=1/3,'lo',np.where(pct>2/3,'hi','mid')),index=pct.index)
    obs.loc[m,'state']=g+'|'+q.astype(str)
sel=obs.state.str.endswith(('|hi','|lo')).values
key=(obs.individual_id.astype(str)+'#'+obs.state).values
u,inv=np.unique(key[sel],return_inverse=True); rows=np.where(sel)[0]
X=f['X']; ip=X['indptr'][:]; G=X.attrs['shape'][1]; acc=np.zeros((len(u),G)); pos=np.full(len(obs),-1); pos[rows]=inv
for s in range(0,len(obs),10000):
    e=min(len(obs),s+10000); a_,b_=ip[s],ip[e]
    Mx=sp.csr_matrix((X['data'][a_:b_],X['indices'][a_:b_],ip[s:e+1]-a_),shape=(e-s,G))
    p=pos[s:e]; k=p>=0
    A=sp.csr_matrix((np.ones(k.sum()),(p[k],np.where(k)[0])),shape=(len(u),e-s)); acc+=(A@Mx).toarray()
meta=pd.DataFrame({'k':u}); meta[['donor','st']]=meta.k.str.split('#',expand=True); meta[['group','lev']]=meta.st.str.split('|',expand=True)
ncell=np.bincount(inv); meta['n']=ncell
L=np.log2(acc/acc.sum(1,keepdims=True)*1e6+1)
genes=pd.read_csv(H+'/work/genes.csv'); sym=genes.iloc[:,0].astype(str).values
res={}
for g in ['Fibroblasts','Macrophages','Monocytes']:
    mg=meta[(meta.group==g)&(meta.n>=5)]
    dd=sorted(set(mg[mg.lev=='hi'].donor)&set(mg[mg.lev=='lo'].donor))
    hi=[mg.index[(mg.donor==d)&(mg.lev=='hi')][0] for d in dd]; lo=[mg.index[(mg.donor==d)&(mg.lev=='lo')][0] for d in dd]
    D=L[hi]-L[lo]; t=D.mean(0)/(D.std(0,ddof=1)/np.sqrt(len(dd))+1e-9)
    expr=(L[hi]>1).mean(0)>=0.3
    res[g]=pd.Series(np.where(expr,t,0),index=sym); res[g+'_lfc']=pd.Series(D.mean(0),index=sym)
    top=res[g].sort_values(ascending=False)
    print(f'\n{g}: {len(dd)} donors; model-state genes (hi vs lo disease score) top 40:'); print(' '.join(top.index[:40]))
out=pd.DataFrame(res); out=out[~out.index.duplicated()]; out.to_csv(HD+'/results_model_state_genes.csv')
obs[['individual_id','condition','cohort','label','dscore']].to_csv(HD+'/helical_results/cell_disease_scores.csv',index=False)
