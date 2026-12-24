"""Audit of laser-lines-250-million-stars: recovery through the quality cut, for the bright stars that carry the limit"""
import sys,numpy as np,pandas as pd,requests
N='nodes/laser-lines-250-million-stars/';sys.path.insert(0,N+'lib');import spec as L,remote as RR
Q=np.load(N+'lib/basis.npz')['Q'];F=pd.read_csv(N+'files.csv.gz');G=F[F.spectra>15000].iloc[[700,2500,4300]];rng=np.random.default_rng(3);o=[]
for x in G.itertuples():
    buf=RR.rng(RR.CDN+x.key,0,x.size)
    for m,f,e,nn in L.groups(buf):
        nc=m.combined_ccds.values;k=(nc>=12)&~m.is_contaminated.values.astype(bool);r,w,ok,mod,c,sn,err=L.residual(f,e,nn,nc,Q);k&=(sn>25);tot=((sn>25)).sum();f,e,nn,nc,sn=f[k],e[k],nn[k],nc[k],sn[k]
        if not len(f):continue
        ns=len(f);s0=rng.choice([10,12,15,20,40],ns);c0=rng.uniform(20,940,ns);g=np.exp(-.5*((np.arange(961)-c0[:,None])/(3/2.3548))**2).astype(np.float32);a=(s0/np.sqrt(np.nansum(g*g/e**2,1))).astype(np.float32)
        r,w,*_=L.residual(f+a[:,None]*g,e,nn,nc,Q);S,_=L.stat(r,w);J=np.clip(np.rint(c0).astype(int),2,958)[:,None]+np.arange(-2,3);i=np.arange(ns);b=J[i,S[1][i[:,None],J].argmax(1)];hit=(S[1,i,b]>=7)&(S[1,i,b]>S[0,i,b])&(S[1,i,b]>S[3,i,b])
        q1=np.array([np.nanpercentile(e[j,max(0,b[j]-20):b[j]+21],90)/max(np.nanpercentile(e[j,max(0,b[j]-20):b[j]+21],10),1e-9) for j in i]);med=np.nanmedian(e,1)[:,None];fin=np.isfinite(e);q2=((e>2.5*med)|(e<med/2.5)).sum(1)/fin.sum(1);o.append(pd.DataFrame(dict(s0=s0,hit=hit,q1=q1,q2=q2,sn=sn,tot=tot/ns)))
    del buf
o=pd.concat(o);o.to_parquet('data/dynamics/audit_l.parquet');print(len(o),'stars with S/N > 25; share of such spectra that enter',round(1/o.tot.mean(),3));print(o.groupby('s0').agg(n=('hit','size'),step2=('hit','mean')).round(3));print(o[['q1','q2']].quantile([.5,.9,.95,.99]).round(3))
