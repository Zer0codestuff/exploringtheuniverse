"""Forecast: wide third stars around dark companions. Kick from the eccentricity (sudden, circular before) -> systemic recoil -> widest third star that stays bound."""
import numpy as np,pandas as pd
d=pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz');d['m2']=d.gamma if False else d.m1*0+np.nan
from scipy.optimize import brentq
# amrf = q/(1+q)^(2/3) for a dark companion
q=np.array([brentq(lambda x:x/(1+x)**(2/3)-a,1e-3,60) for a in d.amrf]);d['m2']=q*d.m1;d['dist']=1000/d.parallax_corrected;d['P']=d.period/365.25;d['a']=np.cbrt((d.m1+d.m2)*d.P**2);d['vo']=29.78*np.sqrt((d.m1+d.m2)/d.a)
D=(d.p_dark_A>.5)|(d.p_dark_B>.5);print(len(d),'dark in one version',D.sum())
for nm,k in(('light 0.45-0.85',d.m2.between(.45,.85)),('0.95-1.2',d.m2.between(.95,1.2)&D),('1.2-2.5',d.m2.between(1.2,2.5)&D),('>2.5',d.m2>2.5)):
    x=d[k];e=x.eccentricity;kick=e*x.vo # typical size for a sudden kick from a circular orbit
    vs=x.m2/(x.m1+x.m2)*kick;amax=2*887.1*(x.m1+x.m2+.4)/vs**2
    # third stars seen: M_G limit at G 20.5 and inner limit 2 arcsec
    MG=20.5-5*np.log10(x.dist/10);inner=2*x.dist
    # share of Sun-like systems with a star at s1 to 1e4 AU: lognormal of Raghavan (mean log a 1.7, sigma 1.52, multiplicity .46) x share of companions brighter than the limit
    from scipy.stats import norm
    fs=.46*(norm.cdf((4-1.7)/1.52)-norm.cdf((np.log10(inner)-1.7)/1.52)).clip(0);fm=np.interp(MG,[6,8,10,12,14,16],[.15,.35,.6,.85,.97,1.]);ex=fs*fm
    print(nm,len(x),'dist',x.dist.quantile([.1,.5,.9]).round(0).tolist(),'e med',round(e.median(),2),'v_orb',round(x.vo.median(),1),'recoil km/s',vs.quantile([.1,.5,.9]).round(1).tolist(),'widest bound AU',amax.quantile([.1,.5,.9]).round(0).tolist(),'inner limit AU',round(inner.median()),'expected third stars',round(ex.sum(),1),'of these where recoil unbinds them',round(ex[amax<inner].sum(),1))
