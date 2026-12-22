import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, pandas as pd, json, glob, census as C
j=json.load(open('data/solarsystem/cat/jplA2.json')); r=pd.DataFrame(j['data'],columns=j['fields']); r=r[r.pdes.str.fullmatch(r'\d+')].set_index(r.pdes[r.pdes.str.fullmatch(r'\d+')].astype(int)); J.JD='data/solarsystem/ctl/'; o=[]
for f in sorted(glob.glob(J.JD+'b??.npz')):
    B=J.Bin(int(f[-6:-4]))
    for i in np.flatnonzero((np.diff(B.a)>0)&(np.diff(B.ga)>5)):
        d=B.get(i); p=J.fit(d); w=C.ngr(p); r2,_=C.rc(p); k=J.scan(p,C.TK); k=k[(k[:,3]>0)&(k[:,3]<150)]; b=k[np.argmax(k[:,1])] if len(k) else np.full(8,np.nan)
        n=d['num']; q=r.loc[n] if n in r.index else None; o.append(dict(num=n,name=(q['name'] if q is not None else ''),H=d['H'],a=d['rec'][4],e=d['rec'][5],nG=p.nG,ng=p.ngp,drop=p.ngdrop,f=p.f,rchi2=r2,A1=w[0],eA1=w[1],A2=w[2],eA2=w[3],A3=w[4],eA3=w[5],JA2=float(q.A2)*1e13 if q is not None else np.nan,eJ=float(q.A2_sigma)*1e13 if q is not None else np.nan,k_t=2010+b[0]/365.25,k_S=b[1],k_T=b[2],k_eT=b[3]))
d=pd.DataFrame(o); d['pull']=(d.A2-d.JA2)/np.hypot(1.06*d.eA2,d.eJ); d['sJ']=(d.JA2/d.eA2).abs(); d.to_csv('programs/solarsystem/controls.csv',index=False,float_format='%.5g'); pd.set_option('display.width',250)
m=d.JA2.notna(); print(d[m].sort_values('sJ',ascending=False).drop(columns=['A1','eA1','A3','eA3','k_S','k_T','k_eT','k_t']).round(4).to_string()); print(d[~m].round(3).to_string())
g=d[m&(d.f<3)&(d.drop_<.3*(d.ng+d.drop_))] if 'drop_' in d else d[m&(d.f<3)]; w=1/np.hypot(1.06*g.eA2,g.eJ)**2; print(len(g),'slope %.3f +- %.3f'%((w*g.A2*g.JA2).sum()/(w*g.JA2**2).sum(),(w*g.JA2**2).sum()**-.5),'pull robust %.2f rms %.2f'%(1.48*np.median(np.abs(g.pull)),np.sqrt((g.pull**2).mean())),'detected above 5 sigma in ours:',(g.A2.abs()>5*1.06*g.eA2).sum(),'expected',(g.sJ>5*1.06).sum())
