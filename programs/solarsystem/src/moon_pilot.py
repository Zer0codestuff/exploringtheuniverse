"""Pilot of goal B (plan in LOG.md 2026-12-29 21:05): moons over the whole mission for 50 random DR4 candidates, the 13 known binaries and 100 matched asteroids that DPAC did not choose.
moon_pilot.py prep : distances from the joint fits -> moon/trd.parquet, moon/sample.csv ; moon_pilot.py run k n : tests -> moon/pilot_k.csv (restartable)"""
import sys,os,glob,time; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd,moonlib as M
D='data/solarsystem/moon/'; KN=[134421,55637,47171,31450,18301,9069,5232,4337,2871,1967,1879,1770,720]
def prep():
    t=pd.read_parquet(D+'tr.parquet'); s=pd.Index(t.transit_id.unique()); Q=[]
    for b in range(20):
        z=np.load(f'data/solarsystem/joint/b{b:02d}.npz'); k=np.isin(z['tid'],s); g=z['geo'][k]; Q.append(pd.DataFrame(dict(transit_id=z['tid'][k],num=z['rec'][z['ix'][k],1].astype(int),tj=g[:,0],rs=g[:,1],D=g[:,2],Rj=z['R'][k],sj=z['sg'][k],nu=z['nu'][k])))
    q=pd.concat(Q).drop_duplicates('transit_id'); m=t.merge(q,on='transit_id',how='left'); print('transits',len(t),'with distance',m.D.notna().sum(),'difference of the two times (s)',((m.t-m.tj)*86400).describe().round(1).to_dict()); print('correlation of the DPAC residual with ours',m[['r','Rj']].dropna().query('abs(r)<5 and abs(Rj)<5').corr().round(3).iloc[0,1])
    m=m[m.D.notna()]; m.to_parquet(D+'trd.parquet'); o=m[m.rej<.5].groupby('source_id').agg(num=('num','first'),cand=('cand','first'),n=('t','size'),G=('G','median')); det=pd.read_csv(D+'det.csv').sort_values('p_value').drop_duplicates('source_id').set_index('source_id'); o=o.join(det[['wobble_period','wobble_period_error','wobble_amplitude','p_value','average_gaia_distance','average_apparent_diam','radius']])
    ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); o['spin']=o.num.map(ph.sP); print('candidates with distances',o.cand.sum(),'of 718')
    c=o[o.cand&~o.num.isin(KN)]; a=c.sample(50,random_state=718).assign(kind='candidate'); k=o[o.num.isin(KN)].assign(kind='known'); u=o[~o.cand&(o.n>=40)]; P=[]; used=set()
    for r in a.itertuples():
        d=((u.G-r.G)/.3)**2+(np.log(u.n/r.n)/.15)**2; d=d[~d.index.isin(used)].nsmallest(2); used|=set(d.index); P.append(u.loc[d.index].assign(kind='control',wobble_period=r.wobble_period,wobble_period_error=r.wobble_period_error,wobble_amplitude=r.wobble_amplitude))
    s=pd.concat([a,k]+P); s.to_csv(D+'sample.csv',float_format='%.6g'); print(s.astype({'spin':float}).groupby('kind')[['n','G','wobble_period','wobble_amplitude','spin']].median().round(2).to_string(),s.kind.value_counts().to_dict())
def obj(g):
    g=g[(g.rej<.5)].sort_values('t'); r=g.r.values-np.median(g.r); e=g.e.values; z=np.abs(r)/np.sqrt(e**2+(1.48*np.median(np.abs(r)))**2); g=g[z<5]; o=M.prep(g.t.values,g.r.values-np.average(g.r,weights=g.W),g.e.values,np.radians(g.ra.values),np.radians(g.dec.values),np.radians(g.pa.values),g.D.values); return o
def judge(f,X,P,eP):
    """real maximum against its own scrambled series: whole range 6 to 250 h and near the published period"""
    out={}; per=24/f; near=np.abs(per-P)<max(3*eP,.03*P)
    for lab,k in (('all',np.ones(len(f),bool)),('near',near)):
        m=X[k].max(0); u=m[1:]; b=u.std()*6**.5/np.pi; a=u.mean()-.5772*b; i=np.argmax(X[k,0]); out.update({f'P_{lab}':per[k][i],f'g_{lab}':m[0],f'n99_{lab}':a-b*np.log(-np.log(.99)),f'p_{lab}':-np.expm1(-np.exp(-(m[0]-a)/b))})
    return out
def main(k,n,N=60):
    t=pd.read_parquet(D+'trd.parquet'); s=pd.read_csv(D+'sample.csv').iloc[k::n]; fn=D+f'pilot_{k}.csv'; O=pd.read_csv(fn).to_dict('records') if os.path.exists(fn) else []; done={x['num'] for x in O}; T=time.time()
    for r in s.itertuples():
        if r.num in done: continue
        rng=np.random.default_rng(r.num); o=obj(t[t.source_id==r.source_id]); P,eP=r.wobble_period,r.wobble_period_error; base=dict(num=r.num,kind=r.kind,n=len(o['t']),G=r.G,Ppub=P,ePpub=eP,Apub=r.wobble_amplitude,spin=r.spin)
        f,X=M.run(o,N,rng); j=judge(f,X,P,eP); A,B,sv=M.orbit(o,24/j['P_all']); base.update(jit=o['j'],off=o['s'],med_e=np.median(o['e']),km1=sv[0],km2=sv[1],mas=sv[0]*M.KM/np.median(o['D']))
        z=M.perms(o,1,rng)[:,1]; W=1/np.sqrt(o['e']**2+o['j']**2); q=dict(o); q['r']=z/W   # quiet copy: scrambled residuals, then a planted moon of the published period and amplitude
        O.append(dict(base,run='real',**j))
        for fac in (1.,.5):
            km=fac*r.wobble_amplitude*np.median(o['D'])/M.KM; p=M.plant(q,P,km,rng); f2,X2=M.run(p,N,rng); O.append(dict(base,run=f'plant{fac}',**judge(f2,X2,P,eP)))
        pd.DataFrame(O).to_csv(fn,index=False,float_format='%.6g'); print(r.num,r.kind,len(o['t']),{a:float('%.3g'%b) for a,b in j.items()},'planted p',['%.1g'%x['p_all'] for x in O[-2:]],round(time.time()-T),flush=True)
def pval(L):
    """Gumbel tail of the real gain against the gains of its own scrambled series"""
    u=L[1:,0]; b=u.std()*6**.5/np.pi; a=u.mean()-.5772*b; return -np.expm1(-np.exp(-(L[0,0]-a)/b)),a-b*np.log(-np.log(.99))
# expected shift of the light centre (km) of known pairs: a*(k^2/(1+k^2)-k^3/(1+k^3)), separation a and size ratio k from the Johnston archive (29 Dec 2026), periods in hours
EXP={720:(17.418,73.47,.05),1879:(47.83,25,.34),2871:(42.47,21,.28),18301:(35.71,18,.26),31450:(53.47,39,.22),4337:(32.974,48,.53),5232:(52.867,34,.83),9069:(30.336,7.2,.3),47171:(45.768,867,.927),1770:(57.456,42,None),1967:(63.1,43,None)}
def circ_main(k,n,N=40):
    t=pd.read_parquet(D+'trd.parquet'); s=pd.read_csv(D+'sample.csv').iloc[k::n]; fn=D+f'pilotc_{k}.csv'; O=pd.read_csv(fn).to_dict('records') if os.path.exists(fn) else []; done={x['num'] for x in O}; T=time.time()
    for r in s.itertuples():
        if r.num in done: continue
        rng=np.random.default_rng(r.num); o=obj(t[t.source_id==r.source_id]); L,f,G=M.circ(o,N,rng); p,n99=pval(L); P=24/L[0,1]; base=dict(num=r.num,kind=r.kind,n=len(o['t']),G=r.G,Ppub=r.wobble_period,ePpub=r.wobble_period_error,Apub=r.wobble_amplitude,spin=r.spin,D=np.median(o['D']),jit=o['j'],off=o['s'],med_e=np.median(o['e']))
        O.append(dict(base,run='real',P=P,gain=L[0,0],n99=n99,p=p,km=M.amp(o,L[0,1],int(L[0,2])))); q=dict(o); q['r']=M.nulls(o,1,rng)[:,1]; pl=[(f'plant{a}',r.wobble_period,a*r.wobble_amplitude*base['D']/M.KM) for a in (1.,.6)]
        if r.num in EXP and EXP[r.num][2]: a,b=EXP[r.num][1:]; pl+=[('expected',EXP[r.num][0],a*(b**2/(1+b**2)-b**3/(1+b**3)))]*8
        for lab,Pp,km in pl: x=M.plant(q,Pp,km,rng); L,f,G=M.circ(x,N,rng); p,n99=pval(L); O.append(dict(base,run=lab,P=24/L[0,1],Ptrue=Pp,kmtrue=km,gain=L[0,0],n99=n99,p=p,km=M.amp(x,L[0,1],int(L[0,2]))))
        pd.DataFrame(O).to_csv(fn,index=False,float_format='%.6g'); x=O[-len(pl)-1]; print(r.num,r.kind,'P %.4f gain %.1f p %.2g km %.2f'%(x['P'],x['gain'],x['p'],x['km']),'| planted',[('%.4g'%y['P'],'%.4g'%y['Ptrue'],'%.1g'%y['p']) for y in O[-len(pl):]][:3],round(time.time()-T),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='circ': circ_main(int(sys.argv[2]),int(sys.argv[3])); sys.exit()
    if sys.argv[1]=='prep': prep()
    else: main(int(sys.argv[2]),int(sys.argv[3]))
