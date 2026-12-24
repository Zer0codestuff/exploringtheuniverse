"""Goal J: error table of the frozen model after opening: splits fitted inside one solution, trail behind the planet, transfer of an artificial deviation through the attitude solution. -> nodes/.../systematics.csv, trail.csv"""
import sys;sys.path[:0]=['programs/dynamics'];from jup_real import *;from jup_final import cols;from jup_agis import sim
O='nodes/jupiter-saturn-bend-starlight/';d=load();sec=json.load(open(D+'secret.json'));T=[];out=lambda p,k,n,v,e:(T.append(dict(planet=p,test=k,part=n,value=round(v,5),error=round(e,5))),print(p,f'{k:24s} {n:20s} {v:+.4f} +- {e:.4f}',flush=True))
for p,g in d.groupby('planet'):
    g=g.sort_values(['pas','jd']);k=sec[p];g['y']-=k[0]*g.main+k[1]*g.quad+k[2]*g.inst;h=g[g.ac.abs()>30].copy();C=cols(h);m=C[0];x0,f0,e0,P0=fit(h,C,bmin=45);out(p,'baseline','',1+x0[0],e0[0])
    z=np.array([(v-M@x0)[0]/M[0,0]**.5 for _,M,v,*_ in P0]);w=np.array([M[0,0] for _,M,*_ in P0]);out(p,'passages','scatter / formal',float(np.sqrt((z**2).mean())),1/np.sqrt(2*len(z)));out(p,'passages','largest weight',float(w.max()/w.sum()),0)
    A=np.array([[M[0,0],v[0]-M[0,1:]@x0[1:]] for _,M,v,*_ in P0]);rng=np.random.default_rng(2);bt=[(lambda i:np.linalg.pinv(sum(P0[j][1] for j in i))@sum(P0[j][2] for j in i))(rng.integers(0,len(P0),len(P0)))[0] for _ in range(1000)];out(p,'passages','bootstrap error',float(np.std(bt)),0)
    b,G,ne=h.b.values,h.g.values,h.nueff.fillna(0).values;ang=np.degrees(np.arctan2(abs(h.ac.values),abs(h['al'].values)))
    S={'distance [arcsec]':(b,[45,95,250,600,3600]),'G magnitude':(G,[0,12,13,14,15,16.5]),'colour nu_eff':(ne,[.1,1.35,1.45,1.55,3]),'telescope':(h.fov.values,[0,1,2]),'before / after planet':(h['al'].values,[-1e5,0,1e5]),'across side':(h.ac.values,[-1e5,0,1e5]),'angle to scan [deg]':(ang,[0,30,60,90]),'date':(h.yr.values,[2014,2016.5,2017.5,2018.8,2021])}
    for n,(v,ed) in S.items():
        M=[(v>=a)&(v<c) for a,c in zip(ed[:-1],ed[1:])];x,f,e,_=fit(h,[m*q for q in M]+C[1:],bmin=45);j=len(M)
        for a,c,i in zip(ed[:-1],ed[1:],range(j)):out(p,n,f'{a:g} to {c:g}',1+x[i],e[i])
    # trail: what happens without the column cut, and if a tenth to half of the trail reached beyond the cut
    x,f,e,_=fit(g,cols(g),bmin=45);out(p,'trail','no column cut',1+x[0],e[0])
    for n,sel,a in(('-12 uas at 30-45 arcsec',(h.ac.abs()<45)&(h['al']>0)&(h['al']<600),-.012),('-25 uas at 30-60 arcsec',(h.ac.abs()<60)&(h['al']>0)&(h['al']<600),-.025)):h['yy']=h.y+a*sel;x,*_=fit(h,C,bmin=45,y='yy');out(p,'trail, artificial shift',n,x[0]-x0[0],0)
    for K in(5,15,30):
        for dn in(300,1500):
            hh=h if p=='jupiter' else h[h.pas.isin(np.random.default_rng(7).choice(h.pas.unique(),200,replace=False))].copy();hh['s']=.01*sim(hh,hh.main.values,K,dn);q=hh[np.isfinite(hh.s)];x,*_=fit(q,cols(q),bmin=45,y='s');out(p,'transfer of a 1% deviation',f'knots {K} s, {dn} stars/deg2',x[0]/.01,0)
    if True:
        r=pd.read_parquet(D+f'resmap_{p}.parquet',columns=['al','ac','rp','sig','z','g']);R=[]
        for lab,s in(('after',1),('before',-1)):
            for a,c in((2,5),(5,10),(10,20),(20,40),(40,80)):
                for u,v in((0,1),(1,2),(2,3.5),(3.5,7)):q=r[(s*r['al']>a*r.rp)&(s*r['al']<=c*r.rp)&(r.ac.abs()>=u*r.rp)&(r.ac.abs()<v*r.rp)];w=1/q.sig**2;R.append(dict(planet=p,side=lab,along_from=a,along_to=c,across_from=u,across_to=v,transits=len(q),shift_uas=round(1e3*(q.z*w).sum()/w.sum(),1),error=round(1e3/np.sqrt(w.sum()),1)))
            q0=r[(s*r['al']>2*r.rp)&(s*r['al']<=40*r.rp)&(r.ac.abs()<15)]
            for a,c in((0,13),(13,14.5),(14.5,17)):q=q0[(q0.g>=a)&(q0.g<c)];w=1/q.sig**2;print(p,'trail',lab,'G',a,c,len(q),round(1e3*(q.z*w).sum()/w.sum(),1),round(1e3/np.sqrt(w.sum()),1))
        R=pd.DataFrame(R);print(R.pivot_table(index=['side','along_from'],columns='across_from',values=['shift_uas','error']).to_string());R.to_csv(O+f'trail_{p}.csv',index=False)
pd.DataFrame(T).to_csv(O+'systematics.csv',index=False)
