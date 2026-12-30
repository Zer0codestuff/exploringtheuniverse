"""Stars shared by the California Legacy Survey and the FGK sample: HD and HIP numbers -> Hipparcos positions (I/239, epoch 1991.25), then match to the Gaia stars moved back; GJ and other names by position are not needed (M dwarfs)."""
import numpy as np, pandas as pd, os
D='data/planets/cj/'; s=pd.read_csv(D+'cls/stellar_parameters.csv',dtype={'name':str}).drop_duplicates('name'); s['nm']=s.name.str.lower().str.strip(); s['hd']=s.nm.str.extract(r'^(\d+)[abc]?$')[0]; s['hip']=s.nm.str.extract(r'^hip\s*(\d+)')[0]
h=pd.read_parquet(D+'hip.parquet').dropna(subset=['ra','de']).rename(columns={'vmag':'V'}); h['hd']=h.hd.map(lambda v:'' if v!=v else str(int(v))); h['hip']=h.hip.astype(int).astype(str); print('Hipparcos stars',len(h))
x=pd.concat([s.dropna(subset=['hd']).merge(h[h.hd!=''].drop(columns='hip'),on='hd'),s.dropna(subset=['hip']).merge(h.drop(columns='hd'),on='hip')],ignore_index=True); print('survey stars',len(s),'with a Hipparcos entry above 18 mas',len(x))
g=pd.read_parquet('programs/planets/out/fgk_sel.parquet').drop_duplicates('source_id'); ra=g.RA_ICRS-g.pmRA/3.6e6*24.75/np.cos(np.radians(g.DE_ICRS)); de=g.DE_ICRS-g.pmDE/3.6e6*24.75; R=[]
for r in x.itertuples():
    d=np.hypot(((ra-r.ra+180)%360-180)*np.cos(np.radians(r.de)),de-r.de)*3600; c=(d<30)
    if c.any(): z=g[c].assign(d=d[c],dG=(g.Gmag[c]-r.V)); z=z[z.dG.between(-1.2,.6)]; z=z.sort_values('d'); R+=[(r.name,z.source_id.iloc[0],z.d.iloc[0],z.dG.iloc[0],r.fe_c,r.mass_c,r.logg_c)] if len(z) else []
R=pd.DataFrame(R,columns='name source_id sep dG fe mass logg'.split()).sort_values('sep').drop_duplicates('source_id'); R.to_parquet(D+'shared.parquet'); print('shared',len(R),'separation median, max',R.sep.median().round(2),R.sep.max().round(1))
if __name__=='__main__':
    b=pd.read_parquet('programs/planets/out/fgk_b.parquet').drop_duplicates('sid').set_index('sid'); us=b.S.notna()&(b.rms1<2.2*b.se)&(b.n>=22); o=pd.read_parquet(D+'open.parquet'); q=R[R.source_id.isin(b[us].index)]
    import sys; sys.path.insert(0,'programs/planets/src'); from cjcls import p,C
    H=p[p.per.between(365.25,3000)&p.mass.between(1,20)].hostname; w=s[s.mass_c.between(.63,1.14)&(s.logg_c>4)&s.fe_c.between(-1,.6)]; hs=set(H)&set(w.name); print('survey dwarfs used',len(w),'hosts',len(hs)); qs=q[q.name.isin(w.name)]
    print('shared with usable sample',len(q),'of these survey dwarfs used in the rate',len(qs),'; shared hosts',sorted(hs&set(q.name)),'| of my 49 hosts in the survey',o.sid.isin(q.source_id).sum(),'quiet shared',(b.lfv[q.source_id]>-2).sum()); print('shared hosts found in the box:',R[R.name.isin(hs)&R.source_id.isin(o.sid)].name.tolist())
