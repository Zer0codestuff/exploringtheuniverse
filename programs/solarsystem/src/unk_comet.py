"""Comets, 1I, 2I and planets against the unidentified movers: JPL elements, two-body, 4 deg search; then exact positions from Horizons as seen from Gaia."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,os,json,io,time,unk_match as M,unk_orb as U,ephem as E; D=U.D; JD=2455197.5
def els():
    f=D+'jplcom.json'
    if not os.path.exists(f):
        r=requests.get('https://ssd-api.jpl.nasa.gov/sbdb_query.api',params=dict(fields='pdes,full_name,epoch,e,q,i,om,w,tp,M1,H',**{'sb-kind':'c'}),timeout=300).json(); json.dump(r,open(f,'w'))
    r=json.load(open(f)); d=pd.DataFrame(r['data'],columns=r['fields'])
    for c in ('epoch','e','q','i','om','w','tp','M1','H'): d[c]=pd.to_numeric(d[c],errors='coerce')
    return d.dropna(subset=['e','q','i','om','w','tp'])
def peri(d):
    r=np.radians; w,n,i=r(d.w.values),r(d.om.values),r(d.i.values); cw,sw,cn,sn,ci,si=np.cos(w),np.sin(w),np.cos(n),np.sin(n),np.cos(i),np.sin(i); P=np.array([cn*cw-sn*sw*ci,sn*cw+cn*sw*ci,sw*si]); Q=np.array([-cn*sw-sn*cw*ci,-sn*sw+cn*cw*ci,cw*si]); q,e=d.q.values,d.e.values; return P,Q,q,e
def kep(q,e,dt):                                  # position in the orbit plane, any eccentricity: Runge-Kutta free, by true anomaly root (Kepler elliptic, hyperbolic, Barker near 1)
    x=np.zeros_like(dt);y=np.zeros_like(dt); par=abs(e-1)<2e-3
    W=np.sqrt(M.GMS/2/q[par]**3)*dt[par]*1.5; s=np.cbrt(W+np.sqrt(W*W+1)); s=s-1/s; x[par]=q[par]*(1-s*s); y[par]=2*q[par]*s
    el=(e<1)&~par; a=q[el]/(1-e[el]); m=np.sqrt(M.GMS/a**3)*dt[el]; m=(m+np.pi)%(2*np.pi)-np.pi; X=m+.85*np.sign(np.sin(m))*e[el]
    for _ in range(60): X-=np.clip((X-e[el]*np.sin(X)-m)/(1-e[el]*np.cos(X)),-.5,.5)
    x[el]=a*(np.cos(X)-e[el]); y[el]=a*np.sqrt(1-e[el]**2)*np.sin(X)
    hy=(e>1)&~par; a=q[hy]/(e[hy]-1); m=np.sqrt(M.GMS/a**3)*dt[hy]; F=np.arcsinh(m/e[hy])
    for _ in range(60): F-=(e[hy]*np.sinh(F)-F-m)/(e[hy]*np.cosh(F)-1)
    x[hy]=a*(e[hy]-np.cosh(F)); y[hy]=a*np.sqrt(e[hy]**2-1)*np.sinh(F); return x,y
def horizons(cmd,jds):
    r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'{cmd}'",OBJ_DATA="'NO'",EPHEM_TYPE="'OBSERVER'",CENTER="'500@-139479'",TLIST=' '.join(f"'{x:.6f}'" for x in jds),QUANTITIES="'1,9'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'",TIME_TYPE="'TT'"),timeout=120).text
    if '$$SOE' not in r: return None,r[-300:]
    return [[x.strip() for x in l.split(',')] for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')],''
def main():
    c=pd.read_csv(D+'census.csv').set_index('source_id'); ids=c.index[c.cls.str.startswith('real')|c.cls.str.contains('moving')|(c.cls.str.startswith('several'))]; o=pd.read_parquet(D+'type5.parquet').dropna(subset=['ra']); g=o[o.source_id.isin(ids)].sort_values('epoch').groupby('source_id').first(); print('targets',len(g)); d=els(); print('comets',len(d)); P,Q,q,e=peri(d); S,pl=U.E.Eph(ast=False).planets(g.epoch.values); ob=np.radians(84381.448/3600); c_,s_=np.cos(ob),np.sin(ob); eph=U.E.Eph(ast=False); out=[]
    for k,(sid,r) in enumerate(g.iterrows()):
        a,b=np.radians(r.ra),np.radians(r.dec); u=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); G=r[['x_gaia','y_gaia','z_gaia']].values.astype(float)-S[:,k]; dt=JD+r.epoch-.01-d.tp.values; x,y=kep(q,e,dt); X=P*x+Q*y; X=np.array([X[0],c_*X[1]-s_*X[2],s_*X[1]+c_*X[2]]); v=X.T-G; dd=np.linalg.norm(v,axis=1); sep=np.degrees(np.arccos(np.clip(v@u/dd,-1,1)))
        for j in np.where(sep<4)[0]:
            if np.linalg.norm(X[:,j])<8: out.append((sid,r.epoch,r.ra,r.dec,r.g_mag,d.pdes.values[j],d.full_name.values[j].strip(),sep[j],np.linalg.norm(X[:,j]),dd[j],d.epoch.values[j]))
        w=(pl[:,:,k]-r[['x_gaia','y_gaia','z_gaia']].values.astype(float)); w/=np.linalg.norm(w,axis=1)[:,None]; z=np.degrees(np.arccos(np.clip(w@u,-1,1)))[4:9]
        if z.min()<3: print('near a giant planet',sid,'JSUNP'[int(z.argmin())],round(z.min(),2),r.g_mag)
    h=pd.DataFrame(out,columns='sid t ra dec g pdes name sep r rho ep'.split()); print('rough pairs',len(h)); h.to_csv(D+'comet_rough.csv',index=False); K=[]
    for n,w in h.groupby('pdes'):
        z,er=horizons(f'DES={n};CAP;NOFRAG',np.sort(w.t.values)+JD); time.sleep(.3)
        if z is None: K.append((n,None)); continue
        w=w.sort_values('t')
        for (_,x),l in zip(w.iterrows(),z):
            f=[v for v in l if v and v not in('*','m','C','N','A')]; ra,de=float(f[1]),float(f[2]); s=np.hypot((ra-x.ra)*np.cos(np.radians(x.dec)),de-x.dec)*3600
            if s<120: print('MATCH',x.sid,x['name'],'%.2f arcsec'%s,'G',x.g,l[3:],'2010+%.3f'%(x.t/365.25))
    print('no answer',[k[0] for k in K][:20],len(K))
if __name__=='__main__': main()
