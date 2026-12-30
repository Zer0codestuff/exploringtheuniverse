"""Completeness and leakage for the cold Jupiter box from the injections only (no detections are read)."""
import numpy as np, pandas as pd, glob; np.seterr(all='ignore'); D='data/planets/cj/'
b=pd.read_parquet('programs/planets/out/fgk_b.parquet',columns=['sid','S','mu','beta','rms1','se','n','lfv','M','plx']); u=b[b.S.notna()&(b.rms1<2.2*b.se)&(b.n>=22)].drop_duplicates('sid').set_index('sid'); NQ=int((u.lfv>-2).sum())
def load(k):
    d=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D+k+'_0*.parquet'))],ignore_index=True); d['lf']=np.log10(np.maximum(-np.expm1(-np.exp(-(d.S-d.sid.map(u.mu))/d.sid.map(u.beta))),1e-99)); return d
B,L=load('box'),load('leak'); BOX=(365.25,3000,1,20)
def ins(P,m,b): return (P>=b[0])&(P<=b[1])&(m>=b[2])&(m<=b[3])
def det(d,SC=22,SA=15,SJ=-9): return (d.S>SC)&(d.Sacc>SA)&(d.Sj>SJ)&(d.lf<-3)&(d.rr<2.2)
def comp(b,sl=-.3,**k): w=B.m**sl; i=ins(B.P,B.m,b); d=det(B,**k)&ins(B.Pf,B.mf,b); return w[i&d].sum()/w[i].sum(), w[d&~i].sum()/w[i].sum(), w[i&det(B,**k)&~ins(B.Pf,B.mf,b)].sum()/w[i].sum(), i.sum()
if __name__=='__main__':
    print('quiet stars',NQ,'usable',len(u))
    for nm,b in dict(box=BOX,short=(365.25,1500,1,20),long=(1500,3000,1,20),known=(100,1400,1,13)).items():
        for lab,k in dict(plain={},strict=dict(SJ=15),S30=dict(SC=30)).items():
            c=comp(b,**k); c2=comp(b,0.,**k) if 1 else 0; c6=comp(b,-.6,**k); print(f'{nm:6s}{lab:7s} inside and measured inside {c[0]:.3f} (flat {c2[0]:.3f}, m^-0.6 {c6[0]:.3f}); migrating in from outside (200 to 8000 d, 0.7 to 40) {c[1]:.3f}; lost by migrating out {c[2]:.3f}; n {c[3]}')
    # leakage per 1000 quiet stars
    from scipy.stats import norm
    lp=np.log10(L.P); M=L.M; q=L.m*9.5458e-4/M; vol=np.log10(2e5/3000)*np.log10(600)      # injections are flat in log P and log m
    f=.44*norm.pdf(lp,5.03,2.28)*(q*np.log(10)/.9)*((q>=.1)&(q<1)); g=.01*((L.m>=13)&(L.m<80))/np.log10(80/13)
    pw=(L.m**-.3); h=((L.m>=1)&(L.m<20)); pl=1/np.log10(3000/365.25)*h*pw/(np.mean(pw[h])*np.log10(20))       # planets: same number per log P as in the box, per planet in the box
    for lab,k in dict(plain={},strict=dict(SJ=15),S30=dict(SC=30)).items():
        for nm,b in dict(box=BOX,short=(365.25,1500,1,20),long=(1500,3000,1,20)).items():
            d=det(L,**k)&ins(L.Pf,L.mf,b); print(f'leak {lab:7s}{nm:6s} n {d.sum():3d}: stars {NQ*(f*d).mean()*vol:.2f}, brown dwarfs {NQ*(g*d).mean()*vol:.2f} expected in the count; planets beyond 3000 d {(pl*d).mean()*vol:.3f} per planet in the box')
