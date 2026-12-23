"""How good is an orbit from one short run of Gaia transits? Known numbered asteroids with the same coverage, against JPL. unk_gaiaonly.py run | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,duckdb,json,unk_link as L,unk_orb as U,unk_fit as F,response as Q; D=L.D; BN=((.2,.6),(.6,1.2),(1.2,2.5),(2.5,7))
COL='source_id,transit_id,epoch,ra,dec,position_angle_scan,g_mag,x_gaia,y_gaia,z_gaia,vx_gaia,vy_gaia,vz_gaia'
def pick(k='05'):
    f=f'data/solarsystem/obs/SsoObservation_{k}_001.parquet'; s=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id'); s=s[s.number_mp>0].set_index('source_id').number_mp; t=duckdb.connect().execute(f"select source_id,transit_id,avg(epoch) t,avg(g_mag) g,count(*) n from read_parquet('{f}') group by 1,2").df().sort_values(['source_id','t']); new=(t.source_id!=t.source_id.shift())|(t.t-t.t.shift()>.95); t['run']=new.cumsum(); r=t.groupby('run').agg(source_id=('source_id','first'),t0=('t','min'),t1=('t','max'),n=('t','size'),g=('g','mean')); r['span']=r.t1-r.t0; r['num']=r.source_id.map(s); r=r[(r.g>19)&r.num.notna()&(r.n>=3)]; P=[r[(r.span>a)&(r.span<=b)&(r.n>=(3,5,7,10)[i])].assign(bin=i) for i,(a,b) in enumerate(BN)]; print([len(x) for x in P]); return f,pd.concat([x.sample(min(len(x),40),random_state=1) for x in P])
def run():
    f,r=pick(); c=duckdb.connect(); R=[]
    for q in r.itertuples():
        try:
            g=c.execute(f"select {COL} from read_parquet('{f}') where source_id={q.source_id} and epoch between {q.t0-.01} and {q.t1+.01}").df(); S=L.Set(); F.load=lambda ids,f_='x',g=g:g.dropna(subset=['ra','dec']).sort_values('epoch'); L.F.load=F.load; S.gaia([q.source_id]); y,t0=L.start([q.source_id]); tr=np.round(t0); y=Q.prop(t0,y[None],np.zeros((1,3)),np.array([tr]))[0,0]; s=L.solve(S,y,tr,it=25); w=Q.state(str(int(q.num)),tr)
            if w is None: continue
            z=(s['y']-w)/L.ST; C=s['C']; d=z@np.linalg.solve(C,z); e=L.elems(s).iloc[0]; e0=L.elems(dict(y=w,t0=tr)).iloc[0]; o=dict(num=int(q.num),bin=q.bin,span=q.span,n=q.n,g=q.g,chi2=s['chi2'],dof=s['dof'],maha=d,da=e.a-e0.a,de=e.e-e0.e,di=e.i-e0.i,a=e0.a,drho=0.)
            for dt in (10,30,100,365):
                p=np.array([Q.planets(tr+dt)[3]]); A,_=L.sky(np.array([s['y'],w]),tr,np.array([tr+dt]),p); o[f's{dt}']=float(np.linalg.norm(A[0,0]-A[0,1])*L.AS); c0,J,_=L.predict(s,np.array([tr+dt]),p); o[f'e{dt}']=float(np.sqrt(np.trace(J[0].T@C@J[0]))*L.AS)
            R.append(o); json.dump(R,open(D+'gaiaonly.json','w'))
        except Exception as ex: print(q.num,repr(ex)[:80],flush=True)
    print('done',len(R))
def read():
    d=pd.DataFrame(json.load(open(D+'gaiaonly.json')))
    for i,(a,b) in enumerate(BN):
        x=d[d.bin==i]
        if len(x): print(f'span {a}-{b} d: {len(x)} asteroids, transits {x.n.median():.0f}; |da| median {x.da.abs().median():.4f} 90% {x.da.abs().quantile(.9):.4f}; |de| {x.de.abs().median():.4f} {x.de.abs().quantile(.9):.4f}; |di| {x.di.abs().median():.3f} {x.di.abs().quantile(.9):.3f}; place after 10, 30, 100, 365 d (arcsec, median / 90%)',[(round(x[f's{k}'].median(),1),round(x[f's{k}'].quantile(.9),1)) for k in (10,30,100,365)],'chi2 of the difference, 6 expected: median %.1f, above 16.8 (1%%): %d'%(x.maha.median(),(x.maha>16.8).sum()))
if __name__=='__main__': {'run':run,'read':read}[sys.argv[1]]()
