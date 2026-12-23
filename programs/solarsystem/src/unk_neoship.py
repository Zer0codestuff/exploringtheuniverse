"""Files of the node unknown-near-earth-asteroid-2019: orbit.json, narrow_orbits.csv, ztf_images.csv, elements, ephemerides, ADES style table."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_neopred as P,unk_neoztf as N,unk_neoztf2 as N2; from scipy.interpolate import CubicSpline as CS; D=N.D; O='nodes/unknown-near-earth-asteroid-2019/'; s=P.load(D+'best10.json'); tb=s['t0']; JD=N.JD
C=(np.array(s['C'])+np.array(s['C']).T)/2; json.dump(dict(note='barycentric ICRF state (au, au/day) at t0 = TDB days since JD 2455197.5; C = covariance in units of step',y=s['y'].tolist(),t0=tb,step=L.ST.tolist(),C=C.tolist(),chi2=s['chi2'],dof=s['dof']),open(O+'orbit.json','w'),indent=1)
Y=P.clones(s,2000); S=L.Q.planets(tb)[0]; e=pd.DataFrame([P.N.full(dict(y=y,t0=tb)) for y in Y[:600]]); n=P.N.full(s); T=pd.DataFrame(dict(element=list(n),value=list(n.values()),error=[e[k].std() for k in n])); T.loc[len(T)]=['q',n['a']*(1-n['e']),(e.a*(1-e.e)).std()]; T.to_csv(O+'elements.csv',index=False); print(T.to_string())
z=np.load(D+'fine.npz'); rho=np.exp(z['lr']); rows=[]
for r in np.arange(.095,.1256,.00075): j=np.argmin(((rho-r)/.0002)**2+(z['rd']/.1)**2); f=CS(z['T'],z['X'][:,j]); rows.append([rho[j],z['a'][j],z['e'][j],z['i'][j],*f(tb),*f(tb,1)])
q=pd.DataFrame(rows,columns=['rho','a','e','i']+[f'y{k}' for k in range(6)]); q.to_csv(O+'narrow_orbits.csv',index=False); print(len(q),'narrow orbits',q.rho.min(),q.rho.max())
l=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(7).reset_index(drop=True); R=[]
for i,x in l.iterrows():
    if i==1: continue            # place lies in a masked area
    m=N2.maps(s,x,half=60); p=m['p']; R.append(dict(jd=x.jd,filter=x.filt,mag_hg=round(p[3][1]+(.35 if x.filt=='zg' else -.1),3),zp=m['zp'],ra=round(p[0][1],5),dec=round(p[1][1],5),file=N2.name(x)))
pd.DataFrame(R).to_csv(O+'ztf_images.csv',index=False); print(pd.DataFrame(R).drop(columns='file').to_string())
