import h5py, numpy as np, os, glob, pandas as pd
from anndata.io import read_elem, write_elem
H=os.environ['HOME']; src=H+'/mnt/Helical/IBDverse_TI_atlas_300k_cells.h5ad'; dst=H+'/mnt/Helical/IBDverse_TI_fib_mac_mono.h5ad'
idx=np.load(H+'/work/idx.npy'); P=sorted(glob.glob(H+'/work/parts/*.npz'))
cnt=np.concatenate([np.load(p)['c'] for p in P]); assert len(cnt)==len(idx)
nnz=int(cnt.sum()); print('cells',len(idx),'nnz',nnz,flush=True)
f=h5py.File(src,'r'); g=h5py.File(dst,'w')
xg=g.create_group('X'); xg.attrs.update({'encoding-type':'csr_matrix','encoding-version':'0.1.0','shape':np.array([len(idx),33538])})
kw=dict(chunks=(1<<20,),compression='gzip',compression_opts=1)
D=xg.create_dataset('data',(nnz,),dtype='float32',**kw); I=xg.create_dataset('indices',(nnz,),dtype='int32',**kw)
n=0
for p in P:
    z=np.load(p); k=len(z['d']); D[n:n+k]=z['d']; I[n:n+k]=z['i']; n+=k
xg.create_dataset('indptr',data=np.concatenate([[0],np.cumsum(cnt)]).astype('int64'))
obs=read_elem(f['obs']).iloc[idx].copy()
for c in obs.select_dtypes('category'): obs[c]=obs[c].cat.remove_unused_categories()
write_elem(g,'obs',obs); write_elem(g,'var',read_elem(f['var']))
for k in ['layers','obsm','varm','obsp','varp','uns']: write_elem(g,k,{})
g.attrs['encoding-type']='anndata'; g.attrs['encoding-version']='0.1.0'; g.close()
import anndata as ad
a=ad.read_h5ad(dst,backed='r'); print(a)
print(pd.crosstab(a.obs.label,a.obs.condition).to_string())
print('donors',a.obs.individual_id.nunique(), a.obs.groupby('condition',observed=True).individual_id.nunique().to_dict())
print('cohort',a.obs.cohort.value_counts().to_dict(),'sex',a.obs.sex.value_counts().to_dict())
print('bytes',os.path.getsize(dst))
