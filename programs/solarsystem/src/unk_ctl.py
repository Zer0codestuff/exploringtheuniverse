"""Targets: first and last transit of every type 5 source, and of 400 hidden known asteroids (200 numbered, 200 unnumbered are taken later) cut to the same number of transits."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,time; from unk_look import tracks,D; from gdr4 import tap; from unk_get import C as COL
def targets(t):
    a=t.groupby('source_id').first().reset_index(); b=t.groupby('source_id').last().reset_index(); a['tid']=a.source_id*10; b['tid']=b.source_id*10-1; q=pd.concat([a,b[b.t>a.t.values]]); return q[['tid','t','x','y','z','gx','gy','gz','g']]
if __name__=='__main__':
    o,t=tracks('type5.parquet'); targets(t).to_parquet(D+'targets_type5.parquet'); nt=t.groupby('source_id').size().values
    s=pd.read_parquet(D+'src.parquet'); rg=np.random.default_rng(5); k=s[(s.number_mp>0)&(s.type==3)&(s.n_observations<60)].sample(300,random_state=5); R=[tap.tap(f"select {COL} from gaiadr4.sso_observation where source_id in ({','.join(map(str,k.source_id[i:i+100]))})",timeout=600) for i in range(0,300,100)]; pd.concat(R).to_parquet(D+'control.parquet'); o,t=tracks('control.parquet'); P=[]
    for sid,g in t.groupby('source_id'):   # one run of nearly consecutive transits, as in the unidentified sources
        g=g.reset_index(drop=True); i=rg.integers(len(g)); m=rg.choice(nt); e=i
        while e+1<len(g) and e-i+1<m and g.t[e+1]-g.t[e]<.6: e+=1
        P.append(g.iloc[i:e+1])
    t=pd.concat(P); t.to_parquet(D+'control_tracks.parquet'); targets(t).to_parquet(D+'targets_control.parquet'); print('control',t.source_id.nunique(),'transits',t.groupby('source_id').size().value_counts().to_dict())
