"""Forecast per origin: how many wide third stars should be left around heavy dark companions?
Each origin is a sudden event in a circular pair (mass lost dM, natal kick vk on the compact object), kept only if it gives the period and
eccentricity the pair has today. The recoil of the pair and the lost mass then act on a third star at projected separation s."""
import numpy as np,pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm,poisson
rng=np.random.default_rng(1);K=29.785
d=pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz')
q=np.array([brentq(lambda x:x/(1+x)**(2/3)-a,1e-3,60) for a in d.amrf]);d['m2']=q*d.m1;d['dist']=1000/d.parallax_corrected;d['P']=d.period/365.25
D=(d.p_dark_A>.5)|(d.p_dark_B>.5)
IN=2.0;OUT=1e4 # arcsec, AU
def expect(x,inn=IN):
    # expected third stars per target, in log separation bins; Raghavan lognormal x share of companions brighter than G 20.5
    MG=20.5-5*np.log10(x.dist/10);fm=np.interp(MG,[6,8,10,12,14,16],[.15,.35,.6,.85,.97,1.])
    g=np.linspace(2,4,21);w=.46*np.diff(norm.cdf((g-1.7)/1.52));c=(g[1:]+g[:-1])/2
    return c,(w[None]*np.asarray(fm)[:,None])*(10**c[None]>inn*x.dist.values[:,None])
def survive(x,c,dMf,vk,n=400000):
    """share of third stars that stay bound: array targets x separations; nan where the origin cannot make the orbit"""
    out=np.full((len(x),len(c)),np.nan);feas=np.zeros(len(x))
    for i,(m1,m2,P,e0) in enumerate(zip(x.m1,x.m2,x.P,x.eccentricity)):
        dM=rng.uniform(*dMf,n);k=rng.uniform(0,1,n)*0+vk;Mp=m1+m2+dM;M=m1+m2
        a0=np.cbrt(M*P*P)*10**rng.uniform(-.6,.6,n);v0=K*np.sqrt(Mp/a0)
        u=rng.normal(size=(n,3));u/=np.linalg.norm(u,axis=1)[:,None]
        vr=np.c_[np.zeros(n),v0,np.zeros(n)]+k[:,None]*u;v2=(vr**2).sum(1);E=v2/K**2/2-M/a0
        a=-M/(2*E);h=np.linalg.norm(np.cross(np.c_[a0,a0*0,a0*0],vr),axis=1)/K
        with np.errstate(invalid='ignore'):e=np.sqrt(np.clip(1-h*h/(M*a),0,None));ok=(E<0)&(abs(np.log(a/np.cbrt(M*P*P)))<.1)&(abs(e-e0)<.07)
        feas[i]=ok.mean()
        if ok.sum()<30:continue
        o=np.flatnonzero(ok)[:4000];V=(m2*(m1/Mp[o])[:,None]*np.c_[o*0,v0[o],o*0]+m2*k[o,None]*u[o]-m1*((m2+dM[o])/Mp[o])[:,None]*np.c_[o*0,v0[o],o*0])/M
        for j,cc in enumerate(c):
            r=10**cc;m3=.4;w=rng.normal(size=(len(o),3));w/=np.linalg.norm(w,axis=1)[:,None]
            vo=K*np.sqrt((Mp[o]+m3)/r)*np.sqrt(rng.uniform(.3,1.7,len(o))) # spread of speed over an eccentric outer orbit
            z=((vo[:,None]*w-V)**2).sum(1);out[i,j]=(z<2*K*K*(M+m3)/r).mean()
    return out,feas
O={'mass loss only, 0.1 to 5 Msun':((.05,5),0.),'kick 5 km/s + 0.1 to 5 Msun lost':((.05,5),5.),'kick 20 + 0.1 to 5':((.05,5),20.),'kick 50 + 0.1 to 5':((.05,5),50.),
   'electron capture or white dwarf collapse: 0.1 to 0.2 lost, kick 0':((.1,.2),0.),'same, kick 5':((.1,.2),5.),'same, kick 20':((.1,.2),20.)}
if __name__=='__main__':
    L=d[d.m2.between(.45,.85)];c,w=expect(L);print('light',len(L),'expected',round(w.sum(),1))
    G={'0.95-1.2 e>0.25':d.m2.between(.95,1.2)&D&(d.eccentricity>.25),'0.95-1.2 e<0.25':d.m2.between(.95,1.2)&D&(d.eccentricity<=.25),'1.2-2.5':d.m2.between(1.2,2.5)&D}
    for inn in(1.,2.):
        for g,k in G.items():
            x=d[k];c,w=expect(x,inn);print('inner limit',inn,g,len(x),'stars, untouched and R=1:',round(w.sum(),1),'| R=0.33:',round(.33*w.sum(),1))
    for g,k in G.items():
        x=d[k];c,w=expect(x,1.);print(g)
        for o,(dm,vk) in O.items():
            s,f=survive(x,c,dm,vk,100000);g0=~np.isnan(s[:,0]);print(f'   {o:68s} can make {g0.mean():.2f} of the orbits; survivors {np.nansum(s*w)/max((w*g0[:,None]).sum(),1e-9):.3f} of the third stars')
