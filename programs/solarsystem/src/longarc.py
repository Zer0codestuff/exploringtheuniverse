"""Near-Earth asteroids whose arc is mostly ATLAS: how many are there, and how far do predictions 20 to 100 years ahead move. longarc.py list (JPL SBDB query and a random sample, MPC positions) | run | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,time,pandas as pd; import response as Q; from fetchneo import fn,D,get,obs
F=D+'neolist.json'
def lst():
    j=get('https://ssd-api.jpl.nasa.gov/sbdb_query.api',params={'fields':'pdes,first_obs,last_obs,data_arc,n_obs_used,H,q,e','sb-group':'neo','sb-kind':'a'}).json(); d=pd.DataFrame(j['data'],columns=j['fields']); d['data_arc']=pd.to_numeric(d.data_arc); d['n_obs_used']=pd.to_numeric(d.n_obs_used); print(len(d),'near-Earth asteroids; arc above 1 yr',(d.data_arc>365).sum(),'above 3 yr',(d.data_arc>1095).sum()); d['pick']=False
    # population where ATLAS can lead: first seen since 2016 and arc of 2 years or more
    p=d[(d.data_arc>730)&(d.first_obs>='2016')]; print('first seen since 2016 with an arc of 2 years or more:',len(p)); k=p.sample(min(len(p),500),random_state=1).index; d.loc[k,'pick']=True; d.to_json(F); 
    for i,x in enumerate(d[d.pick].pdes): obs(x); (i%100==0) and print(i,flush=True)
def run():
    d=pd.read_json(F,dtype={'pdes':str}); L=d[d.pick].pdes.tolist(); out=[]; ye=(2046,2076,2126)
    for i,des in enumerate(L):
        try:
            R,rad=Q.parse(open(D+'mpc/'+fn(des)+'.txt').read()); st=np.array([r[3] for r in R]); b,q=Q.bias(R,st); s,_=Q.sigmas(R,.5); w=1/s**2; at=np.isin(st,Q.AT); o=dict(des=des,n=len(R),nat=int(q.sum()),radar=rad,gaia=int((st=='258').sum()),arc=max(x[0] for x in R)-min(x[0] for x in R),wat=float(w[at].sum()/w.sum()),fat=float(at.mean()))
            if q.any():
                A,t0,Y,ng,res,r=Q.design(des,R); X=Q.prop(t0,Y,ng,np.array([(y-2010)*365.25 for y in ye])); V=(X[:,1:,:3]-X[:,:1,:3])*1.495978707e8   # km per unit parameter
                for nm,sa in (('v',1.),('m',.5),('t',.25)):
                    s,_=Q.sigmas(R,sa); C,B,W=Q.normal(A,s,res); dx=-C@(B.T@(W*b.ravel())); N=(B*W[:,None]).T@B; o['S_'+nm]=float(np.sqrt(max(0,dx@N@dx))); o['km_'+nm]=[float(np.linalg.norm(v.T@dx)) for v in V]; o['skm_'+nm]=[float(np.sqrt(np.linalg.eigvalsh(v.T@C@v)[-1])) for v in V]
            out.append(o)
        except Exception as ex: print('fail',des,repr(ex)[:80],flush=True)
        if i%50==0: print(i,flush=True); json.dump(out,open(D+'longarc.json','w'))
    json.dump(out,open(D+'longarc.json','w')); print('done',len(out))
def read():
    n=pd.read_json(F,dtype={'pdes':str}); P=len(n[(n.data_arc>730)&(n.first_obs>='2016')]); d=pd.DataFrame(json.load(open(D+'longarc.json'))); print('sample',len(d),'of',P,'; near-Earth asteroids known',len(n)); g=d[(d.radar==0)&(d.gaia==0)]
    for f in (.5,.7): k=((d.fat>f)&(d.radar==0)&(d.gaia==0)); print('ATLAS above %.0f%% of the positions, no radar, no Gaia: %d in the sample, so about %.0f +- %.0f'%(100*f,k.sum(),k.mean()*P,np.sqrt(max(k.sum(),1))/len(d)*P)); k=((d.wat>f)&(d.radar==0)&(d.gaia==0)); print('  same by weight (0.5 arcsec): %d, about %.0f'%(k.sum(),k.mean()*P))
    for lab,s in (('all of the sample with affected positions',d[d.nat>0]),('ATLAS above half of the positions',d[(d.nat>0)&(d.fat>.5)])):
        for v in 'vmt':
            S=s['S_'+v].dropna(); z=np.array([[a/b for a,b in zip(x,y)] for x,y in zip(s['km_'+v].dropna(),s['skm_'+v].dropna())]); km=np.array(s['km_'+v].dropna().tolist())
            if len(S): print(lab,'| ATLAS weight',v,'n %d orbit shift in sigma: median %.2f 95%% %.2f max %.2f; above 1: %d'%(len(S),S.median(),S.quantile(.95),S.max(),(S>1).sum()),'| place in 2046, 2076, 2126: median shift km',km.shape and np.median(km,0).round(0),'95%',np.percentile(km,95,axis=0).round(0),'in sigma 95%',np.percentile(z,95,axis=0).round(2))
if __name__=='__main__': {'list':lst,'run':run,'read':read}[sys.argv[1]]()
