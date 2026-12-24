"""Count wide third stars. thirdcount.py blind [inner arcsec] : light companions and ordinary pairs only, plus the number expected for the heavy sample. (`open` is added only after the rules are complete.)"""
import sys,glob,numpy as np,pandas as pd
from scipy.spatial import cKDTree
D='data/dynamics/third/';OUT=1e4;K2=2*887.1 # km2/s2 AU per Msun
def pairs(t,tag,fields=range(9)):
    n=pd.concat([x for x in (pd.read_parquet(f) for f in glob.glob(D+f'near_{tag}/*.parquet')) if len(x)],ignore_index=True);n['f']=(n.k%10).astype(int);n['i']=(n.k//10).astype(int);n=n[n.f.isin(list(fields))]
    a=t.iloc[n.i.values].reset_index(drop=True);n=n.reset_index(drop=True);y=n.f.map({f:(0 if f==0 else .35*np.sin((f-1)*np.pi/4)) for f in range(9)}).values;x=n.f.map({f:(0 if f==0 else .35*np.cos((f-1)*np.pi/4)) for f in range(9)}).values
    de=np.clip(a.dec+y,-89.9,89.9);ra=a.ra+x/np.cos(np.radians(de));dx=((n.ra-ra+180)%360-180)*np.cos(np.radians(de));n['th']=np.hypot(dx,n.dec-de)*3600;n['sep']=n.th/a.plx*1000
    s=np.sqrt(n.parallax_error**2+a.ep**2+.05**2+(.02*a.plx)**2);n['dp']=(n.parallax-a.plx)/s;n['dm']=np.hypot(n.pmra-a.pmra,n.pmdec-a.pmdec);n['em']=np.sqrt((n.pmra_error**2+n.pmdec_error**2)/2+(a.pmra_error**2+a.pmdec_error**2)/2+.05**2)
    M=(a.m1.fillna(.9)+a.m2.fillna(.5)+.4) if 'm1' in a else 1.8;n['vesc']=np.sqrt(K2*M/n.sep)*a.plx/4.7405;n['lim']=1.3*n.vesc+3*n.em;n['MG']=n.raw_g_mean_mag+5*np.log10(a.plx/100)
    n['self']=(n.source_id==a.source_id)|((n.f==0)&(n.th<.3));return n
def good(n,inner):return n[(n.sep<OUT)&(n.th>inner)&(abs(n.dp)<3)&(n.dm<n.lim)&(n.raw_g_mean_mag<20.5)&~n.self&(n.em<1.5)]
def split(t):
    k=((t.p_dark_A>.5)|(t.p_dark_B>.5));H=k&(t.m2.between(1.2,2.5)|(t.m2.between(.95,1.2)&(t.eccentricity>.25)));L=k&t.m2.between(.45,.85);S=(t.m2>.85)&~H;return H.values,L.values,(S&(t.grp=='gams')).values
if __name__=='__main__':
    t=pd.read_parquet(D+'targ1.parquet');inner=float(sys.argv[2]) if len(sys.argv)>2 else 1.;H,L,S=split(t);O=(t.grp=='ord').values;n=pairs(t,'1')
    closed=H|S;n=n[~closed[n.i.values]] # heavy and side groups are removed here, before anything is counted
    print('stars: heavy',H.sum(),'light',L.sum(),'ordinary',O.sum(),'side groups closed',S.sum(),'| targets found again in their own cone',round(n[(n.f==0)&n.self].i.nunique()/(~closed).sum(),3))
    z=good(n,inner);dis=1000/t.plx.values
    for nm,g in(('light',L),('ordinary',O)):
        y=z[g[z.i.values]];r=y[y.f==0];c=y[y.f>0];print(nm,'stars',g.sum(),'targets with a companion',r.i.nunique(),'pairs',len(r),'chance pairs per field',round(len(c)/8,1))
        for lo,hi in((200,500),(500,1000),(1000,2000),(2000,4000),(4000,7000),(7000,10000)):
            u=g&(dis*inner<lo);a=(r.sep.between(lo,hi)&u[r.i.values]).sum();b=(c.sep.between(lo,hi)&u[c.i.values]).sum()/8;print(f'   {lo:5d} to {hi:5d} AU: usable {u.sum():6d} pairs {a:4d} chance {b:6.1f} share {(a-b)/max(u.sum(),1)*100:.2f} +- {np.sqrt(a+b/8)/max(u.sum(),1)*100:.2f}%')
        for lo,hi in((.5,.75),(.75,1),(1,1.5),(1.5,2),(2,3),(3,5),(5,10)):
            q=good(n,.3);q=q[g[q.i.values]&q.th.between(lo,hi)];print(f'   {lo} to {hi} arcsec: pairs {(q.f==0).sum()} chance {(q.f>0).sum()/8:.1f}',end=' |')
        print()
    # expected numbers: mean share of the 100 most similar ordinary pairs (log distance, M_G of the pair, galactic latitude)
    from astropy.coordinates import SkyCoord;import astropy.units as U
    ap=pairs(t,'1',[0]);ap=ap[ap.self].sort_values('th').drop_duplicates('i');G=np.full(len(t),np.nan);G[ap.i.values]=ap.raw_g_mean_mag.values;b=SkyCoord(t.ra.values*U.deg,t.dec.values*U.deg).galactic.b.deg
    X=np.c_[np.log10(dis)/.05,(G+5*np.log10(t.plx.values/100))/.4,np.abs(b)/15];ok=np.isfinite(X).all(1);print('with a magnitude: heavy',(ok&H).sum(),'light',(ok&L).sum(),'ordinary',(ok&O).sum())
    ix=np.flatnonzero(O&ok);tr=cKDTree(X[ix]);from scipy.stats import gamma
    for lo,hi in((0,1e4),(0,2000),(2000,5000),(5000,1e4)):
        y=z[z.sep.between(lo,hi)];has=np.zeros(len(t));has[y[y.f==0].i.unique()]=1;ch=np.bincount(y[y.f>0].i.values,minlength=len(t))/8
        for nm,g in(('light',L&ok),('heavy',H&ok)):
            r,j=tr.query(X[g],100);w=np.bincount(j.ravel(),minlength=len(ix))/100;E=(w*has[ix]).sum();se=np.sqrt((w**2*has[ix]).sum());C=(w*ch[ix]).sum()
            if nm=='heavy':print(f'   heavy, {lo:.0f} to {hi:.0f} AU: EXPECTED {E-C:.1f} +- {se:.1f} (chance {C:.2f}); match radius {np.median(r):.2f}')
            else:
                N=has[g].sum();c=ch[g].sum();print(f'light, {lo:.0f} to {hi:.0f} AU: found {N:.0f} (chance {c:.1f}), expected {E-C:.1f} +- {se:.1f}: R = {(N-c)/(E-C):.2f} ({(gamma.ppf(.025,N)-c)/(E-C):.2f} to {(gamma.ppf(.975,N+1)-c)/(E-C):.2f}); match radius {np.median(r):.2f}')
