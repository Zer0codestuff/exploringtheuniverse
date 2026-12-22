"""Limits on hidden mass loss in the main belt from the census (no detection above threshold ZT)."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd; from final import load; from scipy.stats import norm
ZT=6.5; VG=500.; AU=1.495978707e11; ACC=AU/86400**2
c,g,K=load(); c=c[g].set_index('num'); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); c=c.join(ph[['D','cplx','fam','pV']],how='left')
D=c.D.astype(float); zone=np.where(c.a<2.5,.18,np.where(c.a<2.82,.12,.08)); D=D.where(D>0,1329/np.sqrt(zone)*10**(-c.H/5)); cx=c.cplx.astype(str).str[:1]; rho=np.where(cx.isin(list('CPDBGT')),1600.,np.where(cx.isin(list('SVQAKLOR')),2700.,np.where(cx.isin(list('MXE')),3000.,np.where(c.a>2.7,1700,2300)))); M=np.pi/6*(D*1e3)**3*rho; c['D_']=D
geo=1/(c.a**2*np.sqrt(1-c.e**2)); print(len(c),'D pct',np.percentile(D,[5,25,50,75,95]).round(2))
out=[]
for k in ('A2','A1'):
    e=c['e'+k+'s']*K[k]*1e-13; F1=M*ACC*geo      # newton per unit A at the orbit-averaged r^-2
    Qs=e*F1/VG; print(k,'sigma pct 5 25 50 75 95 (1e-13 au/d2)',np.percentile(e*1e13,[5,25,50,75,95]).round(3),' net mass loss that gives 6.5 sigma, kg/s',np.percentile(ZT*Qs,[5,25,50,75,95]).round(3))
    for nm,s in (('all',np.ones(len(c),bool)),('outer belt a>2.82',c.a>2.82),('dark types',cx.isin(list('CPDBGT'))),('outer, D<5 km',(c.a>2.82)&(D<5)),('Themis family',c.fam.astype(str)=='Themis')):
        for Q in (.01,.03,.1,.3,1.,3.,10.,30.):
            n=norm.cdf(Q/Qs[s]-ZT).sum(); out.append((k,nm,int(s.sum()),Q,n,3/n if n>0 else np.nan))
d=pd.DataFrame(out,columns=['comp','sample','N','Q_kg_s','Neff','f95']); d.to_csv('programs/solarsystem/limits.csv',index=False,float_format='%.4g'); print(d.pivot_table(index=['comp','Q_kg_s'],columns='sample',values='f95').to_string(float_format=lambda x:'%.2e'%x)); print(d.pivot_table(index=['comp','Q_kg_s'],columns='sample',values='Neff').round(0).to_string())
