"""colour of the fades of 4404112795931977984: slope of g against r in magnitudes, from the light curves of Fomichev's deposit
(ZTF, corrected with an ensemble of neighbours), same nights; errors in both axes, bootstrap over blocks of 20 days; test of an extra blue spot or red noise by subsets"""
import pandas as pd,numpy as np
from scipy.optimize import minimize_scalar
D='data/planets/dusty/zen/x/IRAS_F15452-0120_RNAAS/data/ztf_ens_target_%s.csv'
def night(b):
    d=pd.read_csv(D%b); d['n']=np.floor(d.mjd-.0).astype(int); q=d.sd/np.sqrt(d.nctl); g=d.groupby('n').agg(m=('cor','mean'),k=('cor','size'),t=('mjd','mean'),s=('cor','std')); return g
g,r=night('zg'),night('zr'); print('nights g, r',len(g),len(r),'scatter in a night g %.3f r %.3f'%(g.s.median(),r.s.median()))
m=g.join(r,lsuffix='g',rsuffix='r',how='inner'); m=m[abs(m.tg-m.tr)<.25]; x,y,t=m.mr.values,m.mg.values,m.tr.values; print('common nights',len(m),'range r %.2f to %.2f, g %.2f to %.2f'%(x.min(),x.max(),y.min(),y.max()))
def slope(x,y,e,xi=.0):
    f=lambda th:np.sum((lambda z:(z-np.average(z))**2)(y*np.cos(th)-x*np.sin(th)))      # equal errors in both
    th=minimize_scalar(f,bounds=(.3,1.4),method='bounded',options=dict(xatol=1e-6)).x; return np.tan(th)
rng=np.random.default_rng(1)
def rep(k,lab):
    a,b,c=x[k],y[k],t[k]; s=slope(a,b,1); bl=np.unique(c//20); B=[]
    for _ in range(1000):
        w=np.concatenate([np.flatnonzero(c//20==q) for q in rng.choice(bl,len(bl))]); B.append(slope(a[w],b[w],1))
    res=(b-b.mean())-s*(a-a.mean()); lo,hi=np.percentile(B,[2.5,97.5]); print('%-34s n %3d slope %.2f +- %.2f (95%% %.2f to %.2f) | y on x %.2f, 1/(x on y) %.2f | rms about the line %.3f'%(lab,len(a),s,np.std(B),lo,hi,np.polyfit(a,b,1)[0],1/np.polyfit(b,a,1)[0],res.std()/np.sqrt(1+s*s)))
rep(x>-9,'all'); md=np.median(x); rep(x>md,'fainter half'); rep(x<=md,'brighter half'); rep(x>np.percentile(x,75),'faintest quarter')
q=np.quantile(t,[0,1/3,2/3,1])
for i in range(3): rep((t>=q[i])&(t<=q[i+1]),'third %d of the time'%(i+1))
# nights 1 apart: differences, free of slow trends
o=np.argsort(t); a,b,c=x[o],y[o],t[o]; k=np.diff(c)<8; dx,dy=np.diff(a)[k],np.diff(b)[k]; print('differences of neighbouring nights (< 8 d): n %d slope %.2f'%(k.sum(),slope(np.r_[dx,-dx],np.r_[dy,-dy],1)))
# dust laws at the ZTF bands for a 4,200 K star, effective 4,800 and 6,400 A, Cardelli et al. 1989
def ccm(l,R):
    v=1/l-1.82; A=1+.17699*v-.50447*v**2-.02427*v**3+.72085*v**4+.01979*v**5-.77530*v**6+.32999*v**7; Bq=1.41338*v+2.28305*v**2+1.07233*v**3-5.38434*v**4-.62251*v**5+5.30260*v**6-2.09002*v**7; return A+Bq/R
for R in (2.5,3.1,4,5.5): print('interstellar law R_V %.1f: A_g/A_r = %.2f'%(R,ccm(.482,R)/ccm(.645,R)))
