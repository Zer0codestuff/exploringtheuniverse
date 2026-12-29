"""Safe writing (after the stop of the computer on 2026-12-29): temporary name, fsync of file and folder, then rename. And a check that opens every output."""
import os,sys,glob
def _end(t,f):
    for p,fl in((t,os.O_RDWR),): d=os.open(p,fl); os.fsync(d); os.close(d)
    os.replace(t,f); d=os.open(os.path.dirname(f) or ".",os.O_RDONLY); os.fsync(d); os.close(d)
def parquet(d,f): t=f+".tmp"; d.to_parquet(t,compression="zstd"); _end(t,f)
def savez(f,**k):
    import numpy as np; t=f+".tmp"
    with open(t,"wb") as h: np.savez(h,**k)
    _end(t,f)
def bad(f):
    try:
        if f.endswith(".parquet"): import pyarrow.parquet as pq; t=pq.read_table(f); return t.num_columns==0
        if f.endswith((".npz",".npy")):
            import numpy as np; z=np.load(f,allow_pickle=True); [z[k].shape for k in z.files] if f.endswith("z") else z.shape
        return os.path.getsize(f)==0
    except Exception: return True
if __name__=="__main__":      # safe.py <k> <n> <folder> ... : prints every unreadable file
    k,n=int(sys.argv[1]),int(sys.argv[2])
    for d in sys.argv[3:]:
        L=sorted(f for f in glob.glob(d+"/**/*",recursive=True) if f.endswith((".parquet",".npz",".npy")))[k::n]; B=[f for f in L if bad(f)]; print("#",d,len(L),"opened,",len(B),"bad"); print("\n".join(B)) if B else 0
