"""Family clocks: forecast of the slope of the measured drift (from A2) against proper semi-major axis inside asteroid families.
Slope = 1/age if the drift is constant. This file never reads an A2 value, only its error; the look is a separate step.
Ages and V-shape widths: Spoto, Milani, Knezevic 2015 (arXiv:1504.05461), tables 3-6 and 9-12. (IN age, OUT age in Myr; IN, OUT 1/S in au km)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,duckdb,os; from final import load
# number: (age in, age out, drift at 1 km in 1e-4 au/Myr)
AGE={158:(1792,1708,3.4),24:(2447,3782,5.6),847:(1003,669,3.4),1726:(337,328,5.9),668:(532,471,6.1),434:(208,205,3.2),480:(763,950,3.5),808:(338,321,3.5),569:(319,249,6.2),1128:(150,150,5.9),845:(149,163,5.7),
4:(930,1906,3.5),15:(1955,1144,3.6),20:(174,189,3.8),10:(1330,1368,5.6),31:(1309,1160,5.7),3:(550,370,3.4),163:(212,230,6.7),3815:(51,51,6.2),396:(100,91,3.1),606:(48,44,3.8),170:(1932,1932,3.5),1272:(1103,1103,3.5),375:(3483,3483,5.6)}
# Flora: Dykhuis+2014 (arXiv:1404.6707), 910 Myr; Eos: DPAC DR4 families paper (arXiv:2612.04578), 1274 Myr
EXTRA={8:(910,910,3.7),221:(1274,1274,3.4)}
def table():
    c,g,K=load(); c=c[g][['num','H','a','e','eA2s','bin']].copy(); c['s']=c.eA2s*K['A2']            # A2 itself is dropped here
    ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); c=c.join(ph[['ap','famn','fam','D','pV','i','node']],on='num'); c=c[c.famn.notna()&c.ap.notna()]
    n=2*np.pi/(365.25*c.a**1.5); c['q']=2e-13/(n*c.a**2*(1-c.e**2))*365.25e6; c['sd']=c.s*c.q                   # A2 (1e-13) to drift in au/Myr
    pv=ph.groupby('famn').pV.median(); d=c.D.astype(float); c['D']=d.where(d>0,1329/np.sqrt(c.famn.map(pv).fillna(.12).astype(float))*10**(-c.H/5)); R=[]
    for f,(ti,to,k) in {**AGE,**EXTRA}.items():
        m=c[c.famn==f].copy()
        if len(m)<30: continue
        ac=ph.ap.get(f); big=m[m.D<30]; ac=float(big.ap.median()) if f==158 or not ac==ac else float(ac)
        m['x0']=m.ap-ac; m['T']=np.where(m.x0<0,ti,to); m['x']=m.x0*m.D/(k*1e-4*m['T']); m['exp']=m.x0/m['T']; m['old']=f in AGE; R.append(m[(m.x.abs()<1.2)&(m.num!=f)])
    return pd.concat(R,ignore_index=True)
def spins(m):
    p='data/solarsystem/fam/dr4spin.parquet'
    if not os.path.exists(p):
        from gdr4 import tap; q=tap.tap("select number_mp,pole_long,pole_lat,spin_period,ba_ratio from gaiadr4.sso_source where spin_period is not null and number_mp is not null"); q.to_parquet(p)
    s=pd.read_parquet(p).dropna().drop_duplicates('number_mp').set_index('number_mp'); m=m.join(s,on='num'); r=np.radians; l,b=r(m.pole_long),r(m.pole_lat); i,o=r(m.i.astype(float)),r(m.node.astype(float))
    m['cg']=(np.cos(b)*np.cos(l)*np.sin(i)*np.sin(o)-np.cos(b)*np.sin(l)*np.sin(i)*np.cos(o)+np.sin(b)*np.cos(i))*np.where(m.spin_period<0,-1,1); return m
def center(m,col,w): return m[col]-(m[col]*w).groupby(m.famn).transform('sum')/w.groupby(m.famn).transform('sum')
if __name__=='__main__':
    m=spins(table()); w=1/m.sd**2; m['w']=w; m['xc']=center(m,'exp',w); ok=m.cg.notna(); g=m[ok].copy(); u=pd.Series(1.,g.index); g['xx']=center(g,'x',u); g['cc']=center(g,'cg',u)
    rows=[]; F=.8                                                                                                   # 90% agreement on the sense of rotation: true slope = seen / 0.8
    for f,q in m.groupby('famn'):
        h=g[g.famn==f]; eta=(h.xx*h.cc).sum()/(h.xx**2).sum()/F if len(h)>20 else np.nan; ee=h.cc.std()/np.sqrt((h.xx**2).sum())/F if len(h)>20 else np.nan
        rows.append(dict(fam=q.fam.iloc[0],num=int(f),n=len(q),D=q.D.median(),T=q['T'].mean(),err=1e3/np.sqrt((q.w*center(q,'x0',q.w)**2).sum()),slope=1e3/q['T'].mean(),SN=np.sqrt((q.w*q.xc**2).sum()),nspin=len(h),eta=eta,e_eta=ee))
    r=pd.DataFrame(rows).sort_values('SN',ascending=False); r.to_csv('programs/solarsystem/famclock_forecast.csv',index=False,float_format='%.4g'); print(r.round(3).to_string(index=False))
    for lab,s in (('Spoto ages',m.old),('all',m.old|~m.old)):
        h=g[s[g.index]]; eta=(h.xx*h.cc).sum()/(h.xx**2).sum()/F; ee=h.cc.std()/np.sqrt((h.xx**2).sum())/F; I=np.sqrt((m.w*m.xc**2)[s].sum())
        hw=h.w*h.xc*h['T']; etaw=((h.w*h.xc/ (h.D))*h.cc).sum()/((h.w*h.xc/h.D)*h.xx).sum()/F
        print(lab,'members',int(s.sum()),'ideal S/N now %.2f, 20 bins %.2f'%(I,I*np.sqrt(20/m.bin.nunique())),'alignment eta %.3f +- %.3f (information weighted %.3f)'%(eta,ee,etaw),'realistic S/N 20 bins: %.2f, with drift 0.44 of Bennu scaling %.2f'%(I*np.sqrt(20/m.bin.nunique())*etaw,I*np.sqrt(20/m.bin.nunique())*etaw*.44))
