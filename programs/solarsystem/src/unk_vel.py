"""Do the unidentified DR4 sources move inside one transit as they move between transits? Along-scan speed in 40 s against the displacement between transits. Also the place on the sky and the direction of motion."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_look as L; D='data/solarsystem/unk/'
def run(f):
    o,t=L.tracks(f); o=o.dropna(subset=['ra','dec']); R=[]
    for (s,k),g in o.groupby(['source_id','transit_id'],sort=False):
        if len(g)<3: continue
        tt=(g.epoch.values-g.epoch.values.mean())*24; d0=np.radians(g.dec.mean()); x=(g.ra.values-g.ra.mean())*3600*np.cos(d0); y=(g.dec.values-g.dec.mean())*3600; p=np.radians(g.position_angle_scan.values); al=x*np.sin(p)+y*np.cos(p); ac=-x*np.cos(p)+y*np.sin(p)
        c=np.polyfit(tt,al,1); r=al-np.polyval(c,tt); R.append((s,k,c[0],np.polyfit(tt,ac,1)[0],1e3*np.sqrt((r**2).sum()/max(len(g)-2,1)),len(g),np.mean(p),g.epoch.mean(),g.ra.mean(),g.dec.mean(),1e3*np.std(ac),np.ptp(tt)*3600))
    v=pd.DataFrame(R,columns='source_id transit_id val vac rms n pa t ra dec sac dt'.split()); v=v.sort_values(['source_id','t']); v['i']=v.groupby('source_id').cumcount(); a=v[v.i==0].set_index('source_id'); b=v[v.i==1].set_index('source_id'); q=a.join(b,rsuffix='2',how='left'); d0=np.radians(q.dec); h=(q.t2-q.t)*24; q['h']=h; q['mx']=(q.ra2-q.ra)*3600*np.cos(d0)/h; q['my']=(q.dec2-q.dec)*3600/h; q['pal']=q.mx*np.sin(q.pa)+q.my*np.cos(q.pa); q['pal2']=q.mx*np.sin(q.pa2)+q.my*np.cos(q.pa2); return v,q
if __name__=='__main__':
    for f in sys.argv[1:]:
        v,q=run(f); v.to_parquet(D+'vel_'+f); q.to_parquet(D+'velpair_'+f); s=pd.read_csv(D+'type5_summary.csv').set_index('source_id') if 'type5' in f else None
        print(f,len(v),'transits; AL rms mas',v.rms.quantile([.1,.5,.9]).round(2).tolist(),'AL speed',v.val.abs().quantile([.1,.5,.9]).round(2).tolist()); w=q.dropna(subset=['mx']); dv=w.val-w.pal; dv2=w.val2-w.pal2; print(' pairs',len(w),'speed inside minus between: quantiles 5,25,50,75,95',dv.quantile([.05,.25,.5,.75,.95]).round(2).tolist(),dv2.quantile([.05,.25,.5,.75,.95]).round(2).tolist(),'agree within 3 arcsec/h in both',int(((dv.abs()<3)&(dv2.abs()<3)).sum()))
        if s is not None:
            A=pd.read_csv(D+'idA_type5.csv').sid.abs(); w=w.join(s[['elong','eclat','G','ntr','rate_ash']]); w['id']=w.index.to_series().abs().isin(A); w['ok']=(dv.abs()<3)&(dv2.abs()<3); print(w.groupby(['id','ok']).agg(n=('h','size'),h=('h','median'),el=('elong','median'),rate=('rate_ash','median'),ntr=('ntr','median')))
            print(pd.crosstab(pd.cut(w.elong,[0,50,60,80,100,120,130,180]),[w.id,w.ok]))
