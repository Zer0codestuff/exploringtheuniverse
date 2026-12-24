"""Target table for the third star count: dark companions (gams) and ordinary double stars (ord) with their orbit solutions, 9 fields each. thirdtarg.py 1 | 2 (2 = single stars and B stars, after `bright`)"""
import sys,glob,numpy as np,pandas as pd
D='data/dynamics/third/';SH=[(0,0)]+[(.35*np.cos(a),.35*np.sin(a)) for a in np.arange(8)*np.pi/4]
def cones(d,base):
    o=[]
    for f,(x,y) in enumerate(SH):
        de=np.clip(d.dec+y,-89.9,89.9);o.append(pd.DataFrame(dict(k=(base+np.arange(len(d)))*10+f,ra=(d.ra+x/np.cos(np.radians(de)))%360,dec=de,rad=(1.05e4*d.plx/1000+1)/3600)))
    return pd.concat(o,ignore_index=True)
if __name__=='__main__' and sys.argv[1]=='1':
    o=pd.concat([pd.read_parquet(f) for f in glob.glob(D+'orb/*.parquet')],ignore_index=True);print('orbit rows',len(o),'stars',o.source_id.nunique());print(o.solution_type.value_counts().head(12).to_dict())
    A,B,F,G=[o[c+'_thiele_innes'] for c in 'abfg'];u=(A*A+B*B+F*F+G*G)/2;v=A*G-B*F;o['a0']=np.sqrt(u+np.sqrt((u*u-v*v).clip(lower=0))).fillna(o.semi_major_axis);o['A']=o.a0/o.parallax/(o.period/365.25)**(2/3)
    o=o.sort_values('solution_type',key=lambda s:s.str.contains('Alternative')).drop_duplicates('source_id');o.to_parquet(D+'orbits.parquet')
    g=pd.read_parquet(D+'gams.parquet');m=g[['source_id','plx','m1','m2','P','eccentricity','p_dark_A','p_dark_B','phot_g_mean_mag','b','significance']].merge(o.drop(columns=['eccentricity','significance']),on='source_id',how='left');print('dark companions with an orbit row',m.pmra.notna().sum(),'of',len(m),'| parallax used/orbit median',round((m.plx/m.parallax).median(),4),'| period ratio median',round((m.period/365.25/m.P).median(),4),'share within 2%',round((abs(m.period/365.25/m.P-1)<.02).mean(),3))
    m['ep']=m.parallax_error;m['plx0']=m.plx;m['plx']=m.parallax;m['grp']='gams'
    x=o[o.A.between(.08,.35)&(o.period.between(m.period.quantile(.01),m.period.quantile(.99)))&(o.significance>g.significance.quantile(.02))&~o.source_id.isin(g.source_id)&(o.parallax>g.plx.min()*.95)].copy();x['plx']=x.parallax;x['ep']=x.parallax_error;x['grp']='ord'
    e=np.quantile(g.plx,np.linspace(0,1,21));e[0]=0;e[-1]=1e3;i=np.digitize(x.plx,e);print('ordinary pairs available per distance step',np.bincount(i,minlength=21)[1:].tolist());x=pd.concat([x[i==j].sample(min(2000,(i==j).sum()),random_state=1) for j in range(1,21)])
    t=pd.concat([m,x],ignore_index=True).sample(frac=1,random_state=2).reset_index(drop=True);t['P']=t.period/365.25;t=t[t.pmra.notna()].reset_index(drop=True);t.to_parquet(D+'targ1.parquet');c=cones(t,0);c.to_parquet(D+'cones1.parquet');print(t.grp.value_counts().to_dict(),'cones',len(c))
if __name__=='__main__' and sys.argv[1]=='2':
    b=pd.concat([x for x in (pd.read_parquet(f) for f in glob.glob(D+'bright/*.parquet')) if len(x)]+[x.assign(hot=False) for x in (pd.read_parquet(f) for f in glob.glob(D+'fgk/*.parquet')) if len(x)],ignore_index=True);b['hot']=b.hot.astype(bool);b=b.assign(**{c:b[c].astype(float) for c in b.columns if c not in('source_id','hot')},source_id=b.source_id.astype('int64'));b['MG']=b.phot_g_mean_mag+5*np.log10(b.parallax/100);print('rows',len(b),'hot',b.hot.sum())
    t=pd.read_parquet(D+'targ1.parquet');import thirdcount as C;H,L,S=C.split(t);h=t[H]
    # main sequence strip from the ordinary hosts themselves is not needed: hosts of the dark companions define it (colour against M_G of the light group)
    b=b[np.isfinite(b.MG)&b.bp_rp.notna()&b.b.notna()];s=b[~b.hot&~b.source_id.isin(pd.read_parquet(D+'orbits.parquet',columns=['source_id']).source_id)].copy();ms=np.interp(s.bp_rp,[.3,.6,.8,1.,1.5,2.,2.5,3.],[2.2,3.9,5.1,6.1,7.6,8.8,9.9,11.2]);s=s[abs(s.MG-ms)<.9]
    from scipy.spatial import cKDTree
    X=lambda d,mg:np.c_[np.log10(d.parallax)/.04,mg/.3,d.b.abs()/12].astype(float)
    h=h.assign(b=h.b.fillna(30));hm=h.phot_g_mean_mag+5*np.log10(h.parallax/100);q0=X(h,hm);q0=q0[np.isfinite(q0).all(1)];print('heavy used for matching',len(q0),'of',len(h),'single stars to choose from',len(s));s=s[np.isfinite(X(s,s.MG)).all(1)];j=cKDTree(X(s,s.MG)).query(q0,60)[1];s=s.iloc[np.unique(j)].copy();s['grp']='sing'
    q=b[b.hot&b.MG.between(-3.2,1.)&(b.bp_rp<.25)&(b.parallax>1.4)].copy();q['grp']='hot'
    # F, G, K stars at the distances of the hot stars, for the birth rate
    f=b[~b.hot&(b.phot_g_mean_mag<15)].copy();mm=np.interp(f.bp_rp,[.3,.6,.8,1.,1.5],[2.2,3.9,5.1,6.1,7.6]);f=f[f.bp_rp.between(.55,1.2)&(abs(f.MG-mm)<.9)];e=np.quantile(q.parallax,np.linspace(0,1,11));i=np.digitize(f.parallax,e);f=pd.concat([f[i==k].sample(min(2000,(i==k).sum()),random_state=1) for k in range(1,11)]);f['grp']='fgk'
    o=pd.read_parquet(D+'orbits.parquet');o=o[(o.A>.6)&(o.parallax>.66)&(o.significance>5.2)&(o.period<2050)&~o.source_id.isin(t.source_id)].copy();o['grp']='fresh';print('fresh orbits with A > 0.6 outside GAMS',len(o))
    u=pd.concat([s,q,f,o],ignore_index=True);u['plx']=u.parallax;u['ep']=u.parallax_error;u=u.sample(frac=1,random_state=4).reset_index(drop=True);u.to_parquet(D+'targ2.parquet');c=cones(u,0);c.to_parquet(D+'cones2.parquet');print(u.grp.value_counts().to_dict(),'cones',len(c))
