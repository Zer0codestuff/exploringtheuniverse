"""Identification of the unidentified DR4 sources from the candidate lists, rules of LOG.md 2026-12-23 04:52. unk_id.py NAME [NAME...]; `shift` writes the targets with moved dates"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,ephem as E; D='data/solarsystem/unk/'
def ident(nm):
    t=pd.read_parquet(D+f'targets_{nm}.parquet').set_index('tid'); c=pd.read_parquet(D+f'cand_{nm}.parquet'); d=pd.read_parquet(D+'mpcorb.parquet'); d['nopp']=pd.to_numeric(d.nopp,errors='coerce').fillna(1).astype(int); c['sid']=-((-c.tid+5)//10); c['end']=(c.tid!=c.sid*10).astype(int); c['g']=t.g.reindex(c.tid).values; c['short']=(d.nopp.values[c.j]<=1); has2=set(-((-k+5)//10) for k in t.index if k%10!=0)
    a=c[c.end==0]; b=c[c.end==1]; m=a.merge(b[['sid','j','dra','dde','V']],on=['sid','j'],how='left',suffixes=('','2')); m['two']=m.sid.isin(has2); m['sep']=np.hypot(m.dra,m.dde); m['ddiff']=np.hypot(m.dra-m.dra2,m.dde-m.dde2); T=t.reset_index(); T['sid']=-((-T.tid+5)//10); f=T[T.tid==T.sid*10].set_index('sid'); l=T[T.tid!=T.sid*10].set_index('sid'); mo=(2*np.arcsin(np.sqrt(((l[['x','y','z']]-f[['x','y','z']].loc[l.index])**2).sum(1))/2)*206264.8); m['motion']=mo.reindex(m.sid).values; dm=(m.V-m.g).abs(); okm=(dm<1.5)|m.g.isna()&(m.V<22.2)
    A=m[okm&(m.sep<60)&(~m.two|(m.ddiff<3))]; B=m[okm&m.short&m.two&(m.sep<1800)&(m.ddiff<.05*m.motion)&(m.ddiff<30)]; n=len(f); return m,A,B,n,len(has2)
def shift():
    t=pd.read_parquet(D+'targets_type5.parquet'); e=E.Eph(ast=False)
    for k in (7,20):
        q=t.copy(); q['t']=q.t+k; s0,p0=e.planets(t.t.values); s1,p1=e.planets(q.t.values); g=t[['gx','gy','gz']].values+(p1[2]-p0[2]).T/E.K; q[['gx','gy','gz']]=g; q.to_parquet(D+f'targets_shift{k}.parquet')
if __name__=='__main__':
    if sys.argv[1]=='shift': shift(); sys.exit()
    d=pd.read_parquet(D+'mpcorb.parquet'); d['nopp']=pd.to_numeric(d.nopp,errors='coerce').fillna(1).astype(int)
    for nm in sys.argv[1:]:
        m,A,B,n,n2=ident(nm); u=A.sid.nunique(); two=A[A.two]; print(nm,'sources',n,'with two or more transits',n2,'| class A identified',u,'of them with two transits',two.sid.nunique(),'ambiguous',int((A.groupby('sid').size()>1).sum()),'separation median %.1f'%A.sep.median(),'offset change median %.2f'%two.ddiff.median(),'V-G %.2f'%(A.V-A.g).median(),'| class B (one opposition, two transits)',B[~B.sid.isin(A.sid)].sid.nunique()); A=A.assign(des=d.des.values[A.j],name=d.name.values[A.j],nopp=d.nopp.values[A.j],H=d.H.values[A.j],a=d.a.values[A.j],e=d.e.values[A.j],i=d.i.values[A.j]); B=B.assign(des=d.des.values[B.j],name=d.name.values[B.j]); A.to_csv(D+f'idA_{nm}.csv',index=False); B[~B.sid.isin(A.sid)].to_csv(D+f'idB_{nm}.csv',index=False); print('   oppositions of the identified',A.nopp.describe()[['25%','50%','75%']].tolist())
