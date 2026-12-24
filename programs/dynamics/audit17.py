"""Audit of faint-nitrogen-stars-low-mass: metal content needed to explain the faintness; LAMOST gravity scale below the main sequence; kinematics"""
import sys,io,glob,requests,numpy as np,pandas as pd
from scipy.spatial import cKDTree
N='nodes/faint-nitrogen-stars-low-mass/';S=pd.read_parquet(N+'stars.parquet');C=pd.read_csv(N+'candidates.csv');K=pd.read_parquet(N+'raw/cand.parquet')
p=pd.concat([pd.read_parquet(f) for f in glob.glob(N+'raw/patch*.parquet')]).drop_duplicates('source_id').merge(S[['source_id','rs','r0','dg']],on='source_id');p['MG']=p.phot_g_mean_mag+5*np.log10(p.parallax/100)
n=K.merge(C[(C.cnz>4)&(C.cls!='not grey')][['source_id','rs']],on='source_id');n['MG']=n.phot_g_mean_mag+5*np.log10(n.parallax/100);o=[]
for r in n.itertuples():
    q=p[(abs(p.bp_rp-r.bp_rp)<.03)&(p.r0.abs()<.35)];b=[(m,q.MG[(q.mh-m).abs()<.07].median(),((q.mh-m).abs()<.07).sum()) for m in np.arange(-1.2,.55,.1)];b=[x for x in b if x[2]>=8];m=np.array([x[0] for x in b]);g=np.array([x[1] for x in b]);ok=m[g>=r.MG]
    o.append((r.source_id,r.bp_rp,round(r.mh,2),round(r.MG,2),round(np.interp(r.mh,m,g),2),round(r.rs,2),round(m.min(),1),round(g[0],2),'none' if not len(ok) else round(ok.max(),1),round(np.polyfit(m[m>-.6],g[m>-.6],1)[0],2)))
print(pd.DataFrame(o,columns='source_id bp_rp mh MG MG_normal rs lowest_mh MG_there mh_needed slope'.split()).to_string(index=False))
t=[]
for dec in ('10..11','20..21','30..31','40..41','5..6'):
    x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'V/156/dr7slrs','-out':'RAJ2000,DEJ2000,Teff,logg,[Fe/H],snrg','DEJ2000':dec,'Teff':'4300..6300','logg':'>3.6','snrg':'>40','-out.max':'90000'},timeout=600).text;L=[l for l in x.splitlines() if l and not l.startswith('#')];t.append(pd.read_csv(io.StringIO('\n'.join([L[0]]+L[3:])),sep='\t'))
t=pd.concat(t);t.columns=['ra','de','teff','logg','feh','sn'];uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
def lam(d):
    dt=-4.;de=d.dec+d.pmdec*dt/3.6e6;ra=d.ra+d.pmra*dt/3.6e6/np.cos(np.radians(d.dec));h,i=cKDTree(uv(t.ra,t.de)).query(uv(ra,de));k=np.degrees(h)*3600<2.5;return d[k].reset_index(drop=True).join(t.iloc[i[k]].reset_index(drop=True)[['teff','logg','feh']])
j=lam(p);print('LAMOST rows',len(t),'matched to patches',len(j));a=j[j.r0.abs()<.1]
j['dl']=[x.logg-a.logg[(abs(a.teff-x.teff)<60)&(abs(a.feh-x.feh)<.08)].median() for x in j.itertuples()];j['dM']=[x.MG-a.MG[(abs(a.teff-x.teff)<60)&(abs(a.feh-x.feh)<.08)].median() for x in j.itertuples()]
print(j.groupby(pd.cut(j.dM,[-1.6,-1,-.6,-.3,-.1,.1,.2,.3,.45,1.])).agg(n=('dl','size'),dM=('dM','median'),dl=('dl','median'),sd=('dl','std')).assign(expected=lambda x:.4*x.dM).round(3).to_string());print('LAMOST match among the 59:',lam(K).shape[0])
k=K.merge(C[['source_id','cls','cnz']],on='source_id');k=k[(k.cnz>4)&(k.cls!='not grey')];print('tangential speeds',C[(C.cnz>4)&(C.cls!='not grey')].vt.round(0).tolist())
