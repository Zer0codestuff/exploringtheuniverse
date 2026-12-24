import numpy as np, pandas as pd, sys
sys.path.insert(0,'.')
from scipy.stats import chi2
N='nodes/'
# 1. white dwarfs: could a real planet beyond the data length be fitted as heavier than 13 MJ (completeness uses S only)?
i=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/injections.csv');print('inj true P max by sample',i.groupby('sample').true_period.max().to_dict(),'mass max',i.groupby('sample').true_mass.max().to_dict())
r=i[(i.S>22)&(i.S_acc>15)&i.true_mass.between(1,13)&(i['sample']!='fgk')]
for a,b in((400,1400),(1400,2000),(2000,3000),(3000,4000),(4000,6000)):
  x=r[r.true_period.between(a,b)]; 
  if len(x):print('  true P',a,b,len(x),'fitted >13.0:',round((x.companion_mass>13).mean(),3),'median ratio',round((x.companion_mass/x.true_mass).median(),2))
w=pd.read_csv(N+'no-planets-around-white-dwarfs/data/injections.csv');k=(w.S>22)&(w.S_acc>15)&w.separation_au.between(1,5)&w.planet_mass.between(1,13);y=w[k]
print('WD recovered planets by period',np.histogram(y.period,[0,400,1000,1400,2000,3000,6000])[0],'by mass',np.histogram(y.planet_mass,[1,3,6,9,13])[0])
s=pd.read_csv(N+'no-planets-around-white-dwarfs/data/sample.csv');q=s[(s.S>22)&(s.S_acc>15)];print(q.sort_values('planet_mass').round(2).to_string()); print('excluded from inj:',(~s.injected).sum(), s[~s.injected].S.describe().round(1).to_dict())
# 2. own fits
A=pd.read_csv(N+'no-planets-around-white-dwarfs/data/astrometry.csv');Z=pd.read_csv(N+'no-planets-around-white-dwarfs/data/stars.csv')
def fit(d,cols):
  S=np.sin(d.scan_angle);C=np.cos(d.scan_angle);t=d.t;f=d.parallax_factor
  M=[S,C,t*S,t*C,f]+[c(S,C,t) for c in cols]
  n=[c for c in('nuis1','nuis2') if d[c].notna().all() and d[c].std()>0]
  M=np.array(M+[d[c] for c in n]).T/d.sigma.values[:,None];y=(d.w/d.sigma).values
  p,_,_,_=np.linalg.lstsq(M,y,rcond=None);cov=np.linalg.inv(M.T@M);return p,np.sqrt(np.diag(cov)),((y-M@p)**2).sum(),len(y),M.shape[1]
for nm in('EGGR 199','Stein 2051 B','van Maanen 2'):
  z=Z[Z.name.str.contains(nm.replace('van Maanen','Maanen'))].iloc[0];d=A[A.source_id==z.source_id];mu=np.hypot(z.pmra,z.pmdec);u=np.array([z.pmra,z.pmdec])/mu
  b=fit(d,[]);al=fit(d,[lambda S,C,t:t*t/2*(u[0]*S+u[1]*C)]);bo=fit(d,[lambda S,C,t:t*t/2*(u[0]*S+u[1]*C),lambda S,C,t:t*t/2*(-u[1]*S+u[0]*C)])
  k=2*mu*z.parallax/4.74047/206264806*1000 # uas/yr2 per km/s
  print(nm,'mu',round(mu,1),'plx',z.parallax,'rv used',z.rv_used_by_gaia,'chi2 5p',round(b[2],1),'along',round(al[2],1),'2d',round(bo[2],1),'n',b[3],'acc along',round(al[0][5]*1e3,1),'+-',round(al[1][5]*1e3,1),'-> dv',round(-al[0][5]*1e3/k,1),'+-',round(al[1][5]*1e3/k,1),'perp',round(bo[0][6]*1e3,1),round(bo[1][6]*1e3,1),'vt',round(4.74047*mu/z.parallax,1))
# 3. halo ratios
lf=np.log10
for a,b,da,nm in((.52,.49,-.91+.10,'halo/thin'),(.52,.81,-.91+.28,'halo/thick')):print(nm,round(a/b,2),'b',round(lf(a/b)/da,2),'planet law 1.2 expects',round(10**(1.2*da),2))
h=pd.read_csv(N+'halo-stars-substellar-companions/data/stars.csv.gz');print(h.groupby('group').agg(fe=('fe_h','median'),n=('fe_h','count'),m=('star_mass','median'),sp=('speed','median')).round(3))
# 4. M dwarf ratio
rng=np.random.default_rng(1);g=lambda n,N_:rng.gamma(n+.5,1/N_,400000)
R=g(8,915*.601)/g(7,1812*.559);print('small/large .3-3',np.percentile(R,[2.5,50,97.5]).round(2),'P(R<1)',(R<1).mean());R=g(3,915*.979)/g(8,1812*.965);print('1-13',np.percentile(R,[2.5,50,97.5]).round(2),'P(R<.5)',round((R<.5).mean(),2))
