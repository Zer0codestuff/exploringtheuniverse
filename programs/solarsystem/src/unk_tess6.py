"""Final TESS orbit: windows of STEP days from -3.2 to 12.5, bad windows (contaminated by stars, from the null places of unk_tess5) left out, joint fit with Gaia, repeated until stable. unk_tess6.py IN.json OUT.json STEP [SKIPDAYS]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess3 as T3; D=T3.D
q=json.load(open(sys.argv[1])); y,t0=np.array(q['y']),q['t0']; st=float(sys.argv[3]); SK=[(6,8.4)] if len(sys.argv)<5 else [tuple(map(float,x.split(':'))) for x in sys.argv[4].split(',')]
for it in range(3):
    R=pd.concat([T3.measure(y,t0,a,b,st,2. if it==0 else 1.5) for a,b in ((-3.2,1.8),(3.8,5.2),(8.3,12.5))]); R=R[[not any(a<x<b for a,b in SK) for x in R.day]]; G=R[(R.sn>3)&(R.sn-R.sn0<1.5)]; s,z=T3.joint(G,y,t0,3.); y=s['y']
z['sn']=G.sn.values; z['T']=G['T'].values; print(z.round(1).T.to_string()); print(L.show(s)); json.dump(dict(y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof']),open(sys.argv[2],'w')); G.to_csv(sys.argv[2].replace('.json','.csv'),index=False)
import unk_neopred as P,unk_neoztf as N
s=P.load(sys.argv[2]); l=pd.read_csv(N.D+'ztf_list.csv').sort_values('jd').head(7); t=l.jd.values+15/86400-N.JD+N.TT; p=N.place(s,t); print([(round(float(a),4),round(float(b),4),round(float(np.sqrt(np.linalg.eigvalsh(c)[1])),1)) for a,b,c in zip(*p[:3])])
