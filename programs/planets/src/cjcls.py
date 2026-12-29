"""Rate of giants from the California Legacy Survey (Rosenthal et al. 2021) for a chosen box, stellar range and mass definition, from its per-star completeness contours."""
import numpy as np, pandas as pd, re; np.seterr(all='ignore')
from scipy.stats import gamma
D='data/planets/cj/cls/'; s=pd.read_csv(D+'stellar_parameters.csv',dtype={'name':str}).drop_duplicates('name').set_index('name'); p=pd.read_csv(D+'planet_list.csv',dtype={'hostname':str}); p=p[p.status.isin(['K','C','J'])]
C={}
for n in s.index:
    try: c=pd.read_csv(D+f'cont/{n}_contours.csv')
    except FileNotFoundError: continue
    C[n]=(np.log(c['axis'].values),np.log(c[[f'msini_{k}' for k in(10,30,50,70,90)]].values/317.8))
s=s[s.index.isin(C)]; print('stars with contours',len(s),'planets K and C',len(p))
x=np.array([.1,.3,.5,.7,.9])
def comp(n,a,m):      # completeness at semi-major axis a [au], minimum mass m [M_J]; linear between the contours, 0 and 1 outside
    la,L=C[n]; q=np.array([np.interp(np.log(a),la,np.where(np.isfinite(L[:,k]),L[:,k],9)) for k in range(5)]).T; lm=np.log(m); o=np.empty(len(a))
    for i in range(len(a)):
        l=np.maximum.accumulate(q[i]); o[i]=0 if lm[i]<l[0]-(l[1]-l[0])/2 else min(1,np.interp(lm[i],l,x)) if lm[i]<l[-1] else 1.
    return o
rng=np.random.default_rng(1)
def rate(P0,P1,m0,m1,M0,M1,true=False,sl=-.3,g0=4.0,hosts=True,lab='',w=None):
    u=s[s.mass_c.between(M0,M1)&(s.logg_c>g0)]; n=0; N=400
    P=np.exp(rng.uniform(np.log(P0),np.log(P1),N)); mt=(m0**sl+rng.uniform(0,1,N)*(m1**sl-m0**sl))**(1/sl); si=np.sqrt(1-rng.uniform(0,1,N)**2); ms=mt*si if true else mt
    cc=np.array([comp(k,(u.mass_c[k]*(P/365.25)**2)**(1/3),ms).mean() for k in u.index]); n=cc.sum()
    d=p[p.hostname.isin(u.index)&p.per.between(P0,P1)&p.mass.between(m0,m1)]; k=d.hostname.nunique() if hosts else len(d)
    if true:          # planets with minimum mass below m0 whose true mass is inside, and the reverse: ratio of the two counts for the same mass function
        mm=(.2**sl+rng.uniform(0,1,400000)*(80**sl-.2**sl))**(1/sl); sn=mm*np.sqrt(1-rng.uniform(0,1,400000)**2); f=((mm>m0)&(mm<m1)).sum()/((sn>m0)&(sn<m1)).sum(); cm=np.array([comp(z,(u.mass_c[z]*(P/365.25)**2)**(1/3),mt).mean() for z in u.index]); n=cm.sum()/f
    q=gamma.ppf([.16,.5,.84],k+.5)/n*100; print(f'{lab:52s} stars {len(u)} hosts {d.hostname.nunique()} planets {len(d)} completeness {cc.mean():.2f}: {q[1]:.2f}% [{q[0]:.2f}, {q[2]:.2f}]'); return u,d,cc
if __name__=='__main__':
    B=(365.25,3000,1,20)
    rate(*B,.1,3,lab='all stars, minimum mass',g0=0); rate(*B,.65,1.4,lab='0.65 to 1.4 Msun (DPAC stars), minimum mass',g0=0)
    rate(*B,.65,1.4,g0=4,lab='  same, dwarfs only'); u,d,c=rate(*B,.63,1.14,lab='0.63 to 1.14 Msun dwarfs (our stars), minimum mass'); rate(*B,.63,1.14,true=True,lab='  same, TRUE mass'); rate(*B,.63,1.14,true=True,sl=-.01,lab='  same, TRUE mass, flat in log m')
    rate(365.25,1500,1,20,.63,1.14,true=True,lab='  TRUE mass 365 to 1500 d'); rate(1500,3000,1,20,.63,1.14,true=True,lab='  TRUE mass 1500 to 3000 d'); rate(100,1400,1,13,.63,1.14,true=True,lab='  TRUE mass 100 to 1400 d, 1 to 13 (known count)')
    d=d.assign(fe=d.hostname.map(s.fe_c),M=d.hostname.map(s.mass_c)); print(d[['hostname','per','mass','e','fe','M','status']].sort_values('per').round(2).to_string(index=False)); print('metals: hosts',d.fe.mean().round(3),'all',u.fe_c.mean().round(3))
