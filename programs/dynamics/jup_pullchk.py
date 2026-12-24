"""Goal J, after the audit: how much the main value depends on the description of the planet's stray light. All reasonable choices: inner cut, shape and brightness law of the pull term, or no pull term. -> nodes/.../straylight.csv"""
import sys;sys.path[:0]=['programs/dynamics'];from jup_real import *;from jup_final import cols
d=load();sec=json.load(open(D+'secret.json'));T=[]
for p,g in d.groupby('planet'):
    g=g.sort_values(['pas','jd']);k=sec[p];g['y']-=k[0]*g.main+k[1]*g.quad+k[2]*g.inst;h=g[g.ac.abs()>30].copy()
    P=lambda z,n,a:-10**(.4*a*(np.clip(z.g.values,10,17)-15))*z['al'].values/z.b.values/(z.b.values/60)**n
    S={'none':None,'1/b^2, 1/flux (node)':(2,1),'1/b, 1/flux':(1,1),'1/b^3, 1/flux':(3,1),'1/b^2, equal for all stars':(2,0),'1/b^2, 1/sqrt(flux)':(2,.5)}
    for bm in(45,60,90,120,180):
        for nm,s in S.items():
            C=cols(h)[:5]+([] if s is None else [P(h,*s)]);x,f,e,_=fit(h,C,bmin=bm);t=0 if s is None else x[5]/e[5];q=dict(planet=p,inner_cut_arcsec=bm,pull_term=nm,value=round(1+x[0],4),error=round(e[0],4),pull_sigma=round(t,1));T.append(q);print(*q.values(),flush=True)
    # the pull itself if general relativity is taken as given
    x,f,e,_=fit(h,cols(h)[1:],bmin=45);print(p,'pull term with the bending fixed to general relativity [mas at 60 arcsec, G=15]',x[4],e[4])
T=pd.DataFrame(T);T.to_csv('nodes/jupiter-saturn-bend-starlight/straylight.csv',index=False);b=dict(jupiter=.99705,saturn=.9986)
for p,q in T.groupby('planet'):print(p,'range',q.value.min(),q.value.max(),'rms from node value',round(float(np.sqrt(((q.value-b[p])**2).mean())),4),'| cut 45 to 90 only',q[q.inner_cut_arcsec<=90].value.min(),q[q.inner_cut_arcsec<=90].value.max(),round(float(np.sqrt(((q[q.inner_cut_arcsec<=90].value-b[p])**2).mean())),4))
