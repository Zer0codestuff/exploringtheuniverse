import sys; sys.path.insert(0,'programs/planets/src')
from calib import *
import time
d=pd.read_parquet(O+'tr10.parquet'); n=pd.read_parquet(O+'nsd.parquet'); n=n[n.model_type=='lin'].set_index('source_id')
cat=pd.DataFrame(dict(C=n.bp_rp.astype(float),G=n.g_mag.astype(float),rv=n.rv_spect.astype(float),ra=n.ra,dec=n.dec))
t=time.time(); S=load_stars(d,cat,2.0,4.5,6,14.5); print(len(S),time.time()-t)
K=knots(); 
c,H,tot=solve_calib(S,K); print(time.time()-t)
# half-sample cross validation
rng=np.random.default_rng(1); p=rng.permutation(len(S)); A=[S[i] for i in p[::2]]; B=[S[i] for i in p[1::2]]
for tr_,te in ((A,B),(B,A)):
    c,H,_=solve_calib(tr_,K,verbose=False); r0=[];r1=[]
    for s in te:
        b=s['b']; Z,_,_=zmat(b,s['C'],K); 
        for r_,yy in ((r0,b.w.values),(r1,b.w.values-Z@c)):
            q=b.copy(); q['w']=yy; _b,X,y,f=prep(q,s['rv'],s['ra'],s['dec'],order=2,jit=.05,clip=99); r_.append(np.sqrt((f['r']**2).sum()/(len(b)-7)))
    r0,r1=np.array(r0),np.array(r1); print('CV rms before',np.percentile(r0,[25,50,75]),'after',np.percentile(r1,[25,50,75]),'improved frac',(r1<r0).mean())
