"""Dusty star: width of its image in every single CCD window of Gaia (raw EPOCH_IMAGE), against scan angle and time. Controls: stars of the same brightness and colour nearby."""
import sys,os; sys.path[:0]=["programs/dynamics","."]
import numpy as np,pandas as pd,epimg_get as G
from scipy.optimize import least_squares
S=4404112795931977984; G.O=os.path.abspath("data/life/dusty/win"); os.makedirs(G.O,exist_ok=True)
def parse(d):
    """as epimg_get.parse, but also for window class 1 (18 samples along scan, already summed across scan on board)"""
    R=[]; P=G.P
    for r in d.itertuples():
        try: na,nc=P(r.n_samp_al).astype(int),P(r.n_samp_ac).astype(int); q0,xa,sa,ha=P(r.af19_samples),P(r.sample_pos_al),P(r.sample_size_al),P(r.scan_pos_angle); g,bg=P(r.gates),P(r.background); xc,sc=P(r.sample_pos_ac),P(r.sample_size_ac)
        except Exception: BAD.append("parse"); continue
        if len(na)!=10 or len(q0)-(na[1:]*nc[1:]).sum() not in(0,1): BAD.append((r.g_class,len(na),tuple(na[:3]),tuple(nc[:3]),len(q0))); continue
        o=np.r_[0,np.cumsum(na[1:]*nc[1:])]
        for k in range(1,10):
            if na[k]!=18: continue
            q=q0[o[k-1]:o[k]].reshape(18,nc[k])
            if not np.isfinite(q).all() or not np.isfinite(xa[k]+sa[k]): continue
            R.append([r.transit_id,1+((int(r.transit_id)>>15)&3),r.ccd_row,k,g[k],np.radians(ha[k]),xa[k],sa[k],xc[min(k,len(xc)-1)],sc[min(k,len(sc)-1)],bg[min(k,len(bg)-1)]*nc[k],nc[k],*q.sum(1)])
    if BAD: print("skipped",BAD[:3],len(BAD),flush=True)
    return R
BAD=[]; G.parse=parse
def ids():
    d=pd.read_parquet("data/life/dusty/discstat.parquet"); q=d[(d.phot_g_mean_mag.between(12.86,13.0))&(d.bp_rp.between(1.35,2.2))&(d.ruwe<1.15)&(d.source_id!=S)].sort_values("r").head(60); return [S,4413920645806809856,4347091332642895360]+q.source_id.tolist()
def width(m):
    """gaussian fit (position, width, flux; known background) to the 18 samples of each window: returns sigma^2 in mas^2 and its error"""
    y=m[:,11:29] if m.shape[1]>=29 else m[:,-18:]; x=(np.arange(18)-8.5)[None]*m[:,6:7]; bg=np.minimum(np.nanpercentile(y,8,axis=1),np.inf)[:,None]; o=np.full((len(m),2),np.nan)
    f=y-bg; p=np.stack([(f*x).sum(1)/f.sum(1),np.full(len(m),60.),f.sum(1)],1); w=1/np.maximum(y,30.); k=np.exp(-x**2*0)
    for _ in range(12):
        u=(x-p[:,:1])/p[:,1:2]; g=np.exp(-u*u/2)/p[:,1:2]/np.sqrt(2*np.pi)*m[:,6:7]; J=np.stack([p[:,2:]*g*u/p[:,1:2],p[:,2:]*g*(u*u-1)/p[:,1:2],g,np.ones_like(g)],2); W=w*(np.abs(x-p[:,:1])<230); r=f-p[:,2:]*g
        A=np.einsum("nij,ni,nik->njk",J,W,J)+1e-12*np.eye(4); b=np.einsum("nij,ni,ni->nj",J,W,r); s=np.linalg.solve(A,b[:,:,None])[:,:,0]; p=p+np.clip(s[:,:3],[-60,-15,-1e9],[60,15,1e9]); p[:,1]=np.clip(p[:,1],30,150); f=f-0
    e=np.sqrt(np.linalg.inv(A)[:,1,1]); return p[:,1]**2,2*p[:,1]*e,p[:,2]
if __name__=="__main__":
    I=ids(); print(len(I)); G.fetch(I,3)
