import h5py, numpy as np, os, time
from anndata.io import read_elem
H=os.environ['HOME']; src=H+'/mnt/Helical/IBDverse_TI_atlas_300k_cells.h5ad'
f=h5py.File(src,'r'); X=f['X']; ip=X['indptr'][:]
if not os.path.exists(H+'/work/idx.npy'):
    import pandas as pd; lab=pd.Series(np.asarray(read_elem(f['obs']['label'])).astype(str))
    np.save(H+'/work/idx.npy',np.where(lab.str.match(r'^(Fibroblasts|Macrophages|Monocytes)').values)[0])
idx=np.load(H+'/work/idx.npy'); B=15000; t0=time.time()
for b0 in range(0,300000,B):
    p=f'{H}/work/parts/{b0:06d}.npz'
    if os.path.exists(p): continue
    if time.time()-t0>120: print('pause'); break
    rows=idx[(idx>=b0)&(idx<b0+B)]
    a,b=ip[b0],ip[min(b0+B,300000)]
    d=X['data'][a:b]; i=X['indices'][a:b]; lip=ip[b0:min(b0+B,300000)+1]-a
    st=lip[rows-b0]; en=lip[rows-b0+1]
    sel=np.concatenate([np.arange(s,e) for s,e in zip(st,en)]) if len(rows) else np.array([],int)
    np.savez(p,d=d[sel],i=i[sel],c=(en-st))
    print(b0,len(rows),round(time.time()-t0),flush=True)
print('left',sum(not os.path.exists(f'{H}/work/parts/{b:06d}.npz') for b in range(0,300000,B)))
