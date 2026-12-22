"""Ranked list of unexplained accelerations: every asteroid of the census, every statistic (A1, A2, A3, transverse and three-component impulse), probability from the pooled sign-flip null,
corrected for all asteroids and all five statistics. Known accelerations (JPL) are marked only after the ranking. rank.py -> programs/solarsystem/ranking.csv"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd,json,os; from final import load
def tail(x,u=.99):
    x=np.sort(x[np.isfinite(x)]); t=np.quantile(x,u); s=(x[x>t]-t).mean(); return lambda v: np.where(v>t,(1-u)*np.exp(-(v-t)/s),1.)
def main():
    c,g,K=load(); c=c[c.good].copy(); st={k:((c['z'+k]**2).values,(c['n_'+k]**2).values) for k in ('A1','A2','A3')}; st['impulse']=(c.k_S.values,c.n_S.values); st['impulse3']=(c.k3_S.values,c.n3_S.values); N=len(c); P=[]
    for k,(v,n) in st.items(): P.append(tail(n)(np.nan_to_num(v))*N*5)
    P=np.array(P); i=P.argmin(0); c['stat']=np.array(list(st))[i]; c['expected_false']=P.min(0); c['value']=[c['z'+s].values[j] if s in ('A1','A2','A3') else (c.k_S if s=='impulse' else c.k3_S).values[j] for j,s in enumerate(c.stat)]
    j=json.load(open('data/solarsystem/cat/jplA2.json')); f=j['fields']; q=pd.DataFrame(j['data'],columns=f); nm=q[f[0]].astype(str).str.extract(r'(\d+)')[0].astype(float); known={int(a):(float(x),float(s)) for a,x,s in zip(nm,pd.to_numeric(q.A2,errors='coerce'),pd.to_numeric(q.A2_sigma,errors='coerce')) if a==a}
    c['JPL_A2']=[known.get(int(a),(np.nan,))[0]*1e13 for a in c.num]; o=c.sort_values('expected_false'); o=o[o.expected_false<3]; v='programs/solarsystem/autovet.csv'
    if os.path.exists(v): a=pd.read_csv(v); a=a.sort_values('worst').drop_duplicates(['num','test']) if 'test' in a else a; m={(int(r.num),r.test):(r.z,r.worst,r.worst_by) for r in a.itertuples()}; key=lambda r:(r.num,{'impulse':'K','impulse3':'K3'}.get(r.stat,r.stat)); o['worst']=[m.get(key(r),(np.nan,)*3)[1] for r in o.itertuples()]; o['worst_by']=[m.get(key(r),(np.nan,)*3)[2] for r in o.itertuples()]
    cols=['num','mb','H','a','e','f','nG','stat','value','expected_false','A2s','eA2s','JPL_A2']+[k for k in ('worst','worst_by') if k in o]; o[cols].to_csv('programs/solarsystem/ranking.csv',index=False,float_format='%.4g'); pd.set_option('display.width',220); print(N,'asteroids ranked;',len(o),'with fewer than 3 expected false alarms'); print(o[cols].head(30).to_string(index=False,float_format=lambda x:'%.3g'%x))
if __name__=='__main__': main()
