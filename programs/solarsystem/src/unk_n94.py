"""Zero point of station N94 for faint asteroids: its reported magnitudes minus those of other stations for the same known asteroid, both reduced to H."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_known as K,unk_match as M,ephem as E,time,unk_ztf as Z,requests; D=K.D
t=pd.read_parquet(D+'itf/trk.parquet'); n=t[t.st=='N94']; print('N94 isolated tracklets',len(n),'magnitudes',n.mag.quantile([.01,.1,.5,.9,.99]).round(1).tolist()); o=pd.read_parquet(D+'itf/obs.parquet'); print(o[o.st=='N94'].band.value_counts().to_dict())
d=pd.read_parquet(D+'mpcorb.parquet'); d['nopp']=pd.to_numeric(d.nopp,errors='coerce').fillna(1); d=d[(d.H.between(17.8,18.8))&d.a.between(2.4,2.75)&(d.nopp>=6)].sample(70,random_state=2); R=[]
for x in d.itertuples():
    des=x.name[1:x.name.index(')')] if x.name.startswith('(') else x.name
    try: K.obs(des)
    except Exception as ex: continue
    f=D+'mpc_'+des.replace(' ','_').replace('/','_')+'.txt'; L=[l for l in open(f) if len(l)>79 and l[65:70].strip()]
    a=[l for l in L if l[77:80]=='N94']
    if not a: continue
    y=M.states(d[d.des==x.des])[0]; 
    def H(ls):
        q=[]
        for l in ls:
            tt=(pd.Timestamp(int(l[15:19]),int(l[20:22]),int(float(l[23:32])))-pd.Timestamp(2010,1,1)).days+float(l[23:32])%1; z=y.copy(); z=z.astype(float); M.drift(z,tt-x.ep,M.GMS); s=Z.Q.planets(tt); e=s[3]-s[0]; v=z[:3]-e; r,dl=np.linalg.norm(z[:3]),np.linalg.norm(v); al=np.degrees(np.arccos(np.clip(v@z[:3]/r/dl,-1,1))); q.append(float(l[65:70])+{'V':-.15,'G':0,'w':0,'r':.05,'R':.15,'i':.2,'g':-.45,'o':.1,'c':-.2}.get(l[70],0)-5*np.log10(r*dl)-Z.phase(al))
        return q
    b=[l for l in L if l[77:80] in('F51','F52','G96','T08','T05')]; h1,h2=np.array(H(a)),np.array(H(b)); m=[float(l[65:70]) for l in a]; R.append((des,len(a),np.median(m),np.median(h1)-np.median(h2))); print(R[-1],flush=True)
R=np.array([r[3] for r in R]); print('N94 minus others in H: objects',len(R),'median %.2f scatter %.2f'%(np.median(R),R.std()) if len(R) else '')
