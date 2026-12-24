"""Audit of faint-nitrogen-stars-low-mass, corrected text: LAMOST gravities and counts, own code"""
import pandas as pd,numpy as np,requests,io
d='nodes/faint-nitrogen-stars-low-mass/';J=pd.read_csv(d+'lamost_match.csv.gz');S=pd.read_parquet(d+'stars.parquet');print(S.columns.tolist())
J=J.merge(S[['source_id','rs','r0']],on='source_id')
def ref(P,t,f,s=0,w=60,m=.08):
    k=((P.teff-t).abs()<w)&((P.feh-f).abs()<m)&(P.source_id!=s);return (P.logg[k].median(),P.MG[k].median(),k.sum())
on=J[(J.r0.abs()<.1)&(J.rs.abs()<.1)]
M=pd.read_csv(io.StringIO(requests.get('https://raw.githubusercontent.com/DreamScale123/tyc-1463-557-1/HEAD/cn_census/members.csv',timeout=60).text));M=M[M.kind=='member']
print(len(M),'members, logg',M.logg.mean().round(3),'D',M.D_star.mean().round(3),'teff',M.teff.min(),M.teff.max(),'feh',M.feh.min(),M.feh.max())
for nm,P in(('on the sequence',on),('all',J)):
  for w,m,nmin in((60,.08,10),(120,.15,10),(120,.15,5)):
    r=np.array([ref(P,a.teff,a.feh,w=w,m=m) for a in M.itertuples()]);k=r[:,2]>=nmin;x=(M.logg.values-r[:,0])[k];print(nm,w,m,k.sum(),'dl %+.3f +- %.3f expected %+.3f'%(x.mean(),x.std(ddof=1)/k.sum()**.5,.4*M.D_star[k].mean()))
q=np.array([ref(on,a.teff,a.feh,a.source_id) for a in J.itertuples()]);J['dl']=J.logg-q[:,0];J['dM']=J.MG-q[:,1];J=J[q[:,2]>=10]
for lo,hi in((.1,.2),(.2,.3),(.3,.45),(.45,1.2)):
    x=J[(J.dM>lo)&(J.dM<=hi)];print(lo,hi,len(x),'dl %+.3f +- %.3f expected %+.3f; median spectral excess r0 %.2f, bp_rp minus: '%(x.dl.median(),1.25*x.dl.std()/len(x)**.5,.4*x.dM.median(),x.r0.median()))
c=pd.read_csv(d+'candidates.csv');print(c.cls.value_counts().to_dict(),'cnz>4',(c.cnz>4).sum())
g=c[c.cls.isin([v for v in c.cls.unique() if 'not' not in str(v)])];print((c.cnpct>97).sum())
