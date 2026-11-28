import h5py, numpy as np, pandas as pd, os, scipy.sparse as sp
from anndata.io import read_elem
H=os.environ['HOME']; f=h5py.File(H+'/mnt/Helical/IBDverse_TI_fib_mac_mono.h5ad','r')
obs=read_elem(f['obs']); var=read_elem(f['var'])
obs['group']=obs['label'].astype(str).str.split(' ').str[0]  # Fibroblasts/Macrophages/Monocytes
X=f['X']; ip=X['indptr'][:]; n=len(ip)-1; G=X.attrs['shape'][1]
out={}
for key in ['label','group']:
    grp=(obs['individual_id'].astype(str)+'|'+obs[key].astype(str)).values
    u,inv=np.unique(grp,return_inverse=True); out[key]=(u,inv)
acc={k:np.zeros((len(out[k][0]),G),dtype=np.float64) for k in out}
B=10000
for s in range(0,n,B):
    e=min(n,s+B); a,b=ip[s],ip[e]
    M=sp.csr_matrix((X['data'][a:b],X['indices'][a:b],ip[s:e+1]-a),shape=(e-s,G))
    for k,(u,inv) in out.items():
        A=sp.csr_matrix((np.ones(e-s),(inv[s:e],np.arange(e-s))),shape=(len(u),e-s))
        acc[k]+= (A@M).toarray()
for k,(u,inv) in out.items():
    meta=pd.DataFrame({'id':u}); meta[['individual_id','celltype']]=meta.id.str.split('|',expand=True)
    meta['n_cells']=np.bincount(inv)
    d=obs.drop_duplicates('individual_id').set_index('individual_id')[['condition','cohort','sex','age_binned_10']]
    meta=meta.join(d,on='individual_id')
    np.save(f'{H}/work/pb_{k}.npy',acc[k].astype(np.float32)); meta.to_csv(f'{H}/work/pb_{k}_meta.csv',index=False)
    print(k,acc[k].shape)
var.reset_index().rename(columns={'index':'symbol'}).to_csv(H+'/work/genes.csv',index=False)
