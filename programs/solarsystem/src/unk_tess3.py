"""Joint orbit of the Gaia track -4157684062 and the TESS places. unk_tess3.py ORBITFILE DAY0 DAY1 STEP OUTFILE"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess2 as T2; D=T2.D
def pa_(m): 'direction of motion on the sky, from north to east'; w=m['wc']; p,q=w.all_pix2world([m['x']+44,m['x']+44+m['vx']],[m['y'],m['y']+m['vy']],0); return float(np.arctan2((p[1]-p[0])*np.cos(np.radians(q[0])),q[1]-q[0]))
def measure(y,t0,d0,d1,step,rmax=2.5):
    S=T2.stamps(y,t0,d0,d1); tb=float(np.load(D+'fine.npz')['tb']); t=np.array([s['t'] for s in S])-tb; R=[]
    for c in (1,2,3):
        for a in np.arange(d0,d1,step):
            i=[k for k in range(len(S)) if a<=t[k]<a+step and S[k]['ccd']==c]
            if len(i)<8: continue
            g=T2.fitpsf([S[k] for k in i],r=rmax); m=S[i[len(i)//2]]; w=m['wc']; p,q=w.all_pix2world(m['x']+44+g['dx'],m['y']+g['dy'],0); p0,q0=w.all_pix2world(m['x']+44,m['y'],0); R.append(dict(day=t[i].mean(),n=len(i),ccd=c,sn=g['sn'],sn0=g['sn0'],dx=g['dx'],dy=g['dy'],T=20.44-2.5*np.log10(max(g['flux'],1e-3)),T0=20.44-2.5*np.log10(max(g['flux0'],1e-3)),t=m['t'],ra=m['ra']+float(p-p0),dec=m['dec']+float(q-q0),L=g['L'],pa=pa_(m),ea=max(21*g['ea'],3.),err=max(21*g['ec'],3.)))
    return pd.DataFrame(R)
def joint(R,y,t0,snmin=4.):
    S=L.Set(); S.gaia([-4157684062]); r=R[R.sn>snmin]; tp=T2.tess(); a,d=np.radians(r.ra.values),np.radians(r.dec.values); E=np.c_[-np.sin(a),np.cos(a),0*a]; N_=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; cs,sn=np.cos(r.pa.values)[:,None],np.sin(r.pa.values)[:,None]; e1=E*sn+N_*cs; e2=E*cs-N_*sn; S.add(r.t.values,tp(r.t.values),L.uv(r.ra.values,r.dec.values),e1,e2,r.ea.values,r.err.values,[f'T{x:.2f}' for x in r.day]); s=L.solve(S,np.array(y),t0,it=30); n=len(s['t']); g=np.array([str(x)[0]=='T' for x in s['lab']]); z=(s['res']*s['sp']); return s,pd.DataFrame(dict(day=r.day.values,along=z[:n][g],across=z[n:][g],ea=r.ea.values,ec=r.err.values))
if __name__=='__main__':
    q=json.load(open(sys.argv[1])); y,t0=np.array(q['y']),q['t0']; d0,d1,st=map(float,sys.argv[2:5])
    for it in range(2):
        R=measure(y,t0,d0,d1,st,2.5 if it==0 else 2.0); print(R[['day','n','ccd','sn','sn0','dx','dy','T','T0']].round(2).to_string()); s,z=joint(R,y,t0); y=s['y']; print(L.show(s)); print(z.round(1).T.to_string())
    json.dump(dict(y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof']),open(sys.argv[5],'w')); R.to_csv(sys.argv[5].replace('.json','.csv'),index=False)
