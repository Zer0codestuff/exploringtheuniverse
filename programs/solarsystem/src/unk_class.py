"""Orbit class and absolute magnitude of every unidentified moving track, by ranging weighted with the known population.
Weight of a state = likelihood * phase-space density f(a,e,i)/(sqrt(a) e sin i) * rho^5 (log grid in rho, flat in rho-dot) * 10^(s*H). f from catalogue orbits with H < 17.5 (nearly complete in all classes): nothing in it depends on the unidentified tracks.
Checked on the tracks that belong to known asteroids. -> class.csv (probabilities, H quantiles), class_smp.parquet (100 draws per track)"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_orb as U,unk_fit as F; D='data/solarsystem/unk/'; SL=.4 if len(sys.argv)<2 else float(sys.argv[1])
ph=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); CL=['NEO','MC','HUN','MB','OUT']
def cls(a,e): q=a*(1-e); return np.select([q<1.3,q<1.666,(a<2.0),(a<3.6)],[0,1,2,3],4)
m=pd.read_parquet(D+'mpcorb.parquet'); k=m[(m.H<17.5)&(m.e<.99)&(m.a<8)]; ea,ee,ei=np.r_[.5:8:51j],np.r_[0:1:26j],np.r_[0:80:41j]
from scipy.ndimage import gaussian_filter
N=gaussian_filter(np.histogramdd(k[['a','e','i']].values,(ea,ee,ei))[0],.7)+1e-6; print('prior from',len(k),'orbits; classes',np.bincount(cls(k.a.values,k.e.values),minlength=5))
def dens(a,e,i): j=[np.digitize(x,b)-1 for x,b in ((a,ea),(e,ee),(i,ei))]; ok=(a<8)&(a>.5)&(e<1)&(i<80); o=np.zeros(len(a)); o[ok]=N[tuple(x[ok] for x in j)]; return o/(np.sqrt(np.abs(a))*np.maximum(e,.02)*np.sin(np.radians(np.maximum(i,.5))))
def track(sid,rng):
    g=F.load([sid]); sal=U.salof(g); lo,hi,dl=np.log(.01),np.log(6.),.022; a0,a1=-dl,dl; mg=g.g_mag.mean(); best=None
    for it in range(7):
        r=np.exp(np.linspace(lo,hi,61)); q=np.linspace(a0,a1,61); d,t0,dof=U.fit(g,rho=r,rd=q,sal=sal,sac=.6); d=d[np.isfinite(d.chi2)]; mn=d.chi2.min(); w=d[(d.chi2-mn)<30]; 
        if ((d.chi2-mn)<9).sum()>500: break
        hl,hr=(hi-lo)/60,(a1-a0)/60; x=np.log(w.rho); lo,hi=x.min()-1.5*hl,x.max()+1.5*hl; a0,a1=w.rd.min()-1.5*hr,w.rd.max()+1.5*hr
    s=max(1.,mn/max(dof,1)); d=d[(d.e<1)&(d.a>0)].copy(); G=g.sort_values('epoch')[['x_gaia','y_gaia','z_gaia']].mean().values-U.EPH.planets(np.array([t0]))[0][0].T.ravel()[:3]; R=np.linalg.norm(G); al=np.arccos(np.clip((d.r**2+d.rho**2-R*R)/(2*d.r*d.rho),-1,1)); d['H']=(mg if np.isfinite(mg) else 20.4)-5*np.log10(d.r*d.rho)-ph(al)
    lw=-(d.chi2-mn)/2/s+np.log(dens(d.a.values,d.e.values,d.i.values)+1e-300)+5*np.log(d.rho)+SL*np.log(10)*d.H; w=np.exp(lw-lw.max()); w/=w.sum(); j=rng.choice(len(d),200,p=w); z=d.iloc[j][['a','e','i','q','H','rho']].copy(); z['cls']=cls(z.a.values,z.e.values); z['source_id']=sid; return z,mn/max(dof,1),1/(w**2).sum()
if __name__=='__main__':
    c=pd.read_csv(D+'census.csv').set_index('source_id'); com={-4164632357,-4161343285,-4172281477,-4171251926}; ids=[x for x in c.index[c.cls.str.startswith('real')] if x not in com]; rng=np.random.default_rng(1); P=[];Q=[]
    for x in ids: z,ch,ne=track(x,rng); P.append(z); Q.append(dict(source_id=x,known=bool(c.A[x]|c.B[x]),ntr=c.ntr[x],span=c.span_d[x],G=c.G[x],chi=ch,neff=ne,**{n:(z.cls==i).mean() for i,n in enumerate(CL)},H16=z.H.quantile(.16),H50=z.H.median(),H84=z.H.quantile(.84),a=z.a.median(),inc=z.i.median()))
    r=pd.DataFrame(Q); r.to_csv(D+'class.csv',index=False); pd.concat(P).to_parquet(D+'class_smp.parquet'); print(r[~r.known].round(2).to_string(index=False))
    x=pd.concat([pd.read_csv(D+'idA_type5.csv').assign(cl='A'),pd.read_csv(D+'idB_type5.csv').assign(cl='B')]); print(x.columns.tolist())
