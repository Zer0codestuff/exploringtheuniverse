"""Coordinator check: are the hosts of the ultracool 'planet' signals too bright? Own test, not the node's: a running-median sequence of M_K against G-K and of M_H against J-W2, no spectral types, known pairs removed."""
import numpy as np, pandas as pd
from scipy.stats import binom
R='nodes/gaia-brown-dwarf-planets-are-twins/data/'
p=pd.read_csv(R+'ultracool_photometry.csv'); s=pd.read_csv(R+'signals.csv'); s=s[s['sample']=='ultracool']; g=pd.read_csv(R+'gaia_candidates_93.csv')
def ab(d): 
    m=5*np.log10(d.parallax/100); return pd.DataFrame({'c1':d.G-d.Ks,'M1':d.Ks+m,'c2':d.get('J',np.nan)-d.get('W2',pd.Series(np.nan,d.index)),'M2':d.H+m})
P=ab(p); ref=(p.pair.astype(str)!='True')&(p.ruwe_edr3<1.4)&(~p.source_id.isin(s.source_id))
def off(c,M,cr,Mr,k=41):
    out=np.full(len(c),np.nan); cr,Mr=np.asarray(cr),np.asarray(Mr); ok=np.isfinite(cr+Mr); cr,Mr=cr[ok],Mr[ok]
    for i,(a,b) in enumerate(zip(np.asarray(c),np.asarray(M))):
        if not np.isfinite(a+b): continue
        d=np.abs(cr-a); j=np.argsort(d)[:k+1]; j=j[~((d[j]==0)&(Mr[j]==b))][:k]
        if d[j].max()>.6: continue
        q=np.polyfit(cr[j]-a,Mr[j],1); r=Mr[j]-np.polyval(q,cr[j]-a); u=np.abs(r-np.median(r))<.5; q=np.polyfit(cr[j][u]-a,Mr[j][u],1)
        out[i]=q[1]-b
    return out
p['o1']=off(P.c1,P.M1,P.c1[ref],P.M1[ref]); p['o2']=off(P.c2,P.M2,P.c2[ref],P.M2[ref])
print('scatter (MAD) of singles',[round(1.4826*np.nanmedian(np.abs(p[o][ref]-np.nanmedian(p[o][ref]))),2) for o in('o1','o2')])
kp=p.pair.astype(str)=='True'; print('known pairs dK<0.8: median offsets',p[kp&(p.pair_dK<.8)][['o1','o2']].median().round(2).tolist(),'n',(kp&(p.pair_dK<.8)).sum(),'; dK>2:',p[kp&(p.pair_dK>2)][['o1','o2']].median().round(2).tolist(),'n',(kp&(p.pair_dK>2)).sum())
p['o']=p[['o1','o2']].mean(axis=1); base=(p.o[ref]>.4).mean(); print('fraction of the comparison sample above 0.4:',round(base,3),'; all core',round((p.o[p.core==True]>.4).mean(),3))
m=s.merge(p[['source_id','o1','o2','o']],on='source_id',how='left').sort_values('companion_mass')
print(m[['source_id','name','companion_mass','too_bright','mag_above_sequence','o1','o2','o']].round(2).to_string())
k=m[m.o.notna()]; q=k[k.companion_mass.between(1,13.3)]
print('all signals: %d of %d above 0.4 (chance %.0e); 1 to 13.3 M_J: %d of %d (chance %.0e)'%((k.o>.4).sum(),len(k),binom.sf((k.o>.4).sum()-1,len(k),base),(q.o>.4).sum(),len(q),binom.sf((q.o>.4).sum()-1,len(q),base)))
G=ab(g); g['o']=off(G.c1,G.M1,P.c1[ref],P.M1[ref]); b=g[g.gaia_host_mass<.0716]
print('DPAC brown dwarf hosts'); print(b[['source_id','sheet','parallax','gaia_planet_probability','mag_above_sequence','o']].round(2).to_string()); print('above 0.4:',(b.o>.4).sum(),'of',b.o.notna().sum())
