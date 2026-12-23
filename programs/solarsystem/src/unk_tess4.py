"""Add later TESS days to the joint orbit step by step: measure window [a,b), keep detections above 5 sigma within the search radius, refit. unk_tess4.py IN.json IN.csv OUT.json a b step radius"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess3 as T3
q=json.load(open(sys.argv[1])); R0=pd.read_csv(sys.argv[2]); a,b,st,rm=map(float,sys.argv[4:8]); y=np.array(q['y']); t0=q['t0']
for it in range(2):
    R=T3.measure(y,t0,a,b,st,rm if it==0 else 2.); print(R[['day','n','ccd','sn','sn0','dx','dy','T','T0','ra','dec']].round(2).to_string()); g=R[(R.sn>5)&(abs(R.dx)<rm-.15)&(abs(R.dy)<rm-.15)]; A=pd.concat([R0[R0.sn>4],g]).drop_duplicates('day'); s,z=T3.joint(A,y,t0); y=s['y']; print(L.show(s)); print(z.round(1).T.to_string())
json.dump(dict(y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof']),open(sys.argv[3],'w')); A.to_csv(sys.argv[3].replace('.json','.csv'),index=False)
