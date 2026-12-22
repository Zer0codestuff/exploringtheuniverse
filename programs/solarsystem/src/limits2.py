"""How rare are asteroids pushed like the known main-belt comets? JPL gives A2 (Marsden water law g(r)) for 238P/Read (-1.0 +- 0.12 e-10 au/d2, D 0.8 km) and 358P/PANSTARRS (-2.3 +- 0.14 e-10, D 0.6 km).
Each census asteroid gets the drift such a body would have in its place: (a) same active fraction (force per mass ~ 1/D), (b) same gas production (~ 1/D^3), on its own orbit through g(r).
Secular drift of a transverse force f(r): da/dt ~ < f(r) a/r >, compared with our r^-2 law."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd; from final import load; from scipy.stats import norm
ZT=6.5; g=lambda r:.1112620426*(r/2.808)**-2.15*(1+(r/2.808)**5.093)**-4.6142
E_=(np.arange(256)+.5)*2*np.pi/256
def weight(f,a,e):
    a=np.atleast_1d(a)[:,None];e=np.atleast_1d(e)[:,None]; r=a*(1-e*np.cos(E_)); return (f(r)*a/r*(1-e*np.cos(E_))).mean(1)
def sample():
    c,gd,K=load(); c=c[gd].set_index('num'); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); c=c.join(ph[['D','cplx','fam']],how='left'); D=c.D.astype(float); pv=np.where(c.a<2.5,.18,np.where(c.a<2.82,.12,.08)); c['D_']=D.where(D>0,1329/np.sqrt(pv)*10**(-c.H/5)); c['sA2']=c.eA2s*K['A2']; return c
def main():
    c=sample(); a,e=c.a.values,c.e.values; w=weight(g,a,e)/weight(lambda r:r**-2.,a,e); cx=c.cplx.astype(str).str[:1]; S={'all main belt':np.ones(len(c),bool),'outer belt (a>2.82)':(c.a>2.82).values,'outer, D<5 km':((c.a>2.82)&(c.D_<5)).values,'dark types':cx.isin(list('CPDBGT')).values,'Themis family':(c.fam.astype(str)=='Themis').values}; R=[]
    print('asteroids',len(c),'median D',round(c.D_.median(),2),'median sigma A2',round(c.sA2.median(),3))
    for nm,A,D0 in (('238P',1000.,.8),('358P',2300.,.64)):
        for sc,p in (('same active fraction',1),('same gas production',3)):
            for f in (1.,.1,.01):
                z=A*f*w*(D0/c.D_.values)**p/c.sA2.values; P=norm.cdf(z-ZT)
                for s,m in S.items(): R.append((nm,sc,f,s,int(m.sum()),np.median(z[m]),P[m].sum(),3/max(P[m].sum(),1e-9)))
    d=pd.DataFrame(R,columns=['comet','scaling','strength','sample','N','median_sigma','Neff','f95']); d.to_csv('programs/solarsystem/limits_mbc.csv',index=False,float_format='%.4g'); print(d.to_string(float_format=lambda x:'%.3g'%x))
if __name__=='__main__': main()
