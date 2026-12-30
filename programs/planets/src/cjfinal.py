"""Cold Jupiter rates with the corrected chance test: whole sample, stars outside the velocity survey (independent), shared stars (completeness check), own mass and metal slopes, and the hypotheses with slope errors."""
import sys; sys.path.insert(0,'programs/planets/src'); from cjcomp import *; from cjopen import a,d,R; from scipy.stats import gamma; import os
def lf2(x,z): return np.log10(np.maximum(-np.expm1(-np.exp(-(x-z.mu2)/z.be2)),1e-99))
nb=pd.read_parquet(D+('null_box.parquet' if os.path.exists(D+'null_box.parquet') else 'null_box_part.parquet')).set_index('k'); B['k']=range(len(B)); B=B[B.k.isin(nb.index)].copy(); B['mu2'],B['be2']=B.k.map(nb.mu2),B.k.map(nb.be2); B['lf']=lf2(B.S,B).fillna(0)
nl=pd.read_parquet(D+'null_leak.parquet').set_index('k'); L['k']=range(len(L)); L['mu2'],L['be2']=L.k.map(nl.mu2),L.k.map(nl.be2); L['lf']=lf2(L.S,L).fillna(0)
import cjcomp; cjcomp.B,cjcomp.L=B,L
from scipy.stats import norm
def leaks(b,N):
    lp=np.log10(L.P); q=L.m*9.5458e-4/L.M; vol=np.log10(2e5/3000)*np.log10(600); f=.44*norm.pdf(lp,5.03,2.28)*(q*np.log(10)/.9)*((q>=.1)&(q<1)); g=.01*((L.m>=13)&(L.m<80))/np.log10(80/13); x=det(L)&ins(L.Pf,L.mf,b); return N*((f+g)*x).mean()*vol
BX=dict(short=(365.25,1500,1,20),long=(1500,3000,1,20),box=BOX,known=(100,1400,1,13))
if __name__=='__main__':
    print('injections with the new test',len(B),'of 8528; stars',B.sid.nunique())
    # control on real planets
    f=D+('null_real.parquet' if os.path.exists(D+'null_real.parquet') else 'null_real_part.parquet'); m=pd.read_parquet(f).merge(pd.read_parquet(D+'real_inj.parquet'),on=['i','sid']); z=pd.read_parquet(D+'real.parquet'); m['lfn']=lf2(m.S,m); ok=(m.S>22)&(m.Sacc>15)&(m.rr<2.2)&m.Pf.between(365.25,3000)&m.mf.between(1,20); w=pd.DataFrame(dict(old=(ok&(m.lf<-3)).groupby(m.i).mean(),new=(ok&(m.lfn<-3)).groupby(m.i).mean())).join(z[['sid','pl_orbper','pl_bmassj']]); w=w[w.pl_orbper.between(365.25,3000)&w.pl_bmassj.between(1,20)].sort_values('new',ascending=False).drop_duplicates('sid'); w['hit']=w.sid.isin(d.sid)
    for lab,k in (('all',w.pl_orbper>0),('P < 1500',w.pl_orbper<1500),('P > 1500',w.pl_orbper>=1500)): q=w[k]; print(f'CONTROL {lab}: {len(q)} stars, found {q.hit.sum()}; expected old {q.old.sum():.1f}, new {q.new.sum():.1f} +- {np.sqrt((q.new*(1-q.new)).sum()):.1f}')
    sh=pd.read_parquet(D+'shared.parquet').source_id; h=pd.read_parquet(D+'mh_gaia.parquet').set_index('source_id').fe; a['shared']=a.sid.isin(sh); a['fe']=a.sid.map(h); qt=a[(a.lfv>-2)|a.sid.isin(d.sid)]
    for lab,s in (('ALL',qt),('NOT in the survey',qt[~qt.shared]),('shared',qt[qt.shared])):
        for nm in('short','long','box'):
            b=BX[nm]; dd=d[d.sid.isin(s.sid)&d.P.between(*b[:2])]; k=len(dd); c=comp(b); fa=c[0]+c[1]; lk=leaks(b,len(s)); q=(gamma.ppf([.025,.16,.5,.84,.975],k+.5)-lk)/(len(s)*fa)*100; print(f'{lab:18s}{nm:6s} N {len(s)} hosts {k} factor {fa:.3f} leaks {lk:.1f}: {q[2]:.2f}% [{q[1]:.2f}, {q[3]:.2f}], 95% {q[0]:.2f} to {q[4]:.2f}')
    print('mean mass, metals: all %.3f %.3f; outside the survey %.3f %.3f; shared %.3f %.3f'%(qt.M.mean(),qt.fe.mean(),qt[~qt.shared].M.mean(),qt[~qt.shared].fe.mean(),qt[qt.shared].M.mean(),qt[qt.shared].fe.mean()))
    qt.assign(host=qt.sid.isin(d.sid))[['sid','M','fe','shared','host','G','plx','n']].to_parquet(D+'final_sample.parquet')
