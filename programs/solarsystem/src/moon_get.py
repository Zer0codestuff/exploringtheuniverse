"""All CCD rows of the 718 DR4 moon candidates and of control asteroids from the bulk SsoObservation files, averaged per transit as in Liberato et al. 2026.
moon_get.py -> data/solarsystem/moon/ccd.parquet, tr.parquet"""
import glob,numpy as np,pandas as pd,pyarrow.parquet as q,pyarrow.compute as pc,pyarrow as pa,time
D='data/solarsystem/moon/'; C=['source_id','transit_id','epoch','fov','ra','dec','ra_error_random','dec_error_random','ra_dec_correlation_random','ra_error_systematic','dec_error_systematic','ra_dec_correlation_systematic','g_mag','position_angle_scan','phase_angle','al_orbit_residual','obs_rejected_by_fit','angular_size','x_gaia_geocentric','y_gaia_geocentric','z_gaia_geocentric']
det=pd.read_csv(D+'det.csv'); ids=set(det.source_id); rng=np.random.default_rng(718); out=[]; T=time.time()
for f in sorted(glob.glob('data/solarsystem/obs/*.parquet')):
    s=q.ParquetFile(f); a=s.read(columns=['source_id']).column(0); u=np.unique(a.to_numpy()); n=set(rng.choice(u,60,replace=False)); w=pa.array(list(ids|n)); m=pc.is_in(a,value_set=w)   # 60 random asteroids per file as controls, cut to the matched ones later
    if pc.any(m).as_py(): out.append(s.read(columns=C).filter(m).to_pandas())
    if len(out)%20==0: print(f[-13:],len(out),round(time.time()-T),flush=True)
d=pd.concat(out); d.to_parquet(D+'ccd.parquet')
p=np.radians(d.position_angle_scan); si,co=np.sin(p),np.cos(p)
for k,o in (('random','er'),('systematic','es')): x,y,c=d['ra_error_'+k],d['dec_error_'+k],d['ra_dec_correlation_'+k]; d[o]=np.sqrt(np.maximum((si*x)**2+(co*y)**2+2*si*co*c*x*y,1e-6))
d['rej']=d.obs_rejected_by_fit.astype(float); d=d[np.isfinite(d.al_orbit_residual)&np.isfinite(d.epoch)&(d.er>0)]; d['w']=1/d.er**2; d['wr']=d.w*d.al_orbit_residual; g=d.groupby(['source_id','transit_id'],sort=False)
t=g.agg(t=('epoch','mean'),n=('w','size'),W=('w','sum'),wr=('wr','sum'),es=('es','mean'),sd=('al_orbit_residual','std'),ra=('ra','mean'),dec=('dec','mean'),pa=('position_angle_scan','median'),ph=('phase_angle','mean'),G=('g_mag','mean'),fov=('fov','first'),rej=('rej','mean'),size=('angular_size','mean'),x=('x_gaia_geocentric','mean'),y=('y_gaia_geocentric','mean'),z=('z_gaia_geocentric','mean')).reset_index()
t['r']=t.wr/t.W; t['e']=1/np.sqrt(t.W); t=t.sort_values(['source_id','t']); t['cand']=t.source_id.isin(ids); t.to_parquet(D+'tr.parquet'); print(len(d),len(t),t.source_id.nunique(),t[t.cand].source_id.nunique(),round(time.time()-T))
