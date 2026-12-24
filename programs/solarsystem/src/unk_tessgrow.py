"""Joint orbit of a Gaia track and TESS: places measured in pieces of the sector with the current orbit, orbit fitted (full perturbations), window doubled until the sector ends. unk_tessgrow.py ID SECTOR [START.json] -> tesstrk/orb_ID.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,glob,unk_tesstrk as T,unk_link as L; from scipy.spatial.transform import Rotation; D=T.D; TD=T.TD; AS=L.AS
def sky(y,t0,t,tp): u,_=L.sky(np.asarray(y)[None],t0,t,tp(t)); u=u[:,0]; return np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2]))
def pieces(y,t0,tb,sec,d0,d1,step,tp,N=90,r=4.):
    tg=np.arange(tb+d0,tb+d1+.01,.1); ra,de=sky(y,t0,tg,tp); u=L.uv(ra,de); cs=[0]
    for k in range(len(tg)):
        if np.linalg.norm(u[k]-u[cs[-1]])*AS/21>48: cs.append(k)
    out=[]
    for j,k in enumerate(cs):
        k2=cs[j+1] if j+1<len(cs) else len(tg)-1
        if k2<=k: continue
        m=(k+k2)//2; f=glob.glob(TD+f'cut_{sec}_*'); c=T.cube(round(float(ra[m])*50)/50,round(float(de[m])*50)/50,sec,tg[k]-1.3,tg[k2]+1.3,N)
        if c is None or len(c[0])<20: continue
        t,C,V,w,ref=T.prepare(c); use=(t>=tg[k])&(t<tg[k2])
        if use.sum()<5: continue
        t,C,V=t[use],C[use],V[use]; a,d=sky(y,t0,t,tp); x,yy=w.all_world2pix(a,d,0,quiet=True); g=np.arange(-r,r+.01,.25); gx,gy=[q.ravel() for q in np.meshgrid(g,g)]; e=np.arange(tb+d0,tb+d1+step,step)
        for lo in e:
            m=(t>=lo)&(t<lo+step)
            if m.sum()<6: continue
            P=(t[m],C[m],V[m],w,ref,np.ones(m.sum(),bool)); sn,fl,v=T.stack([P],[(np.broadcast_to(x[m],(len(gx),m.sum()))+gx[:,None],np.broadcast_to(yy[m],(len(gx),m.sum()))+gy[:,None])]); b=sn.argmax(); mid=t[m].mean(); i=np.abs(t[m]-mid).argmin(); p=w.all_pix2world([[x[m][i]+gx[b],yy[m][i]+gy[b]],[x[m][i],yy[m][i]]],0); c0=len(g)**2//2; out.append(dict(day=mid-tb,t=t[m][i],n=int(m.sum()),sn=float(sn[b]),sn0=float(sn[c0]),dx=float(gx[b]),dy=float(gy[b]),ra=float(a[m][i]+p[0,0]-p[1,0]),dec=float(d[m][i]+p[0,1]-p[1,1]),T=float(20.44-2.5*np.log10(max(fl[b],1e-3)))))
    return out
def joint(sid,R,y,t0,tp,smin=5.):
    'joint fit; pieces of the sector more than 4 errors off are dropped (stars that vary, bright neighbours), three rounds'
    r=[q for q in R if q['sn']>smin]
    for it in range(4):
        S=L.Set().gaia([sid] if np.isscalar(sid) else sid); a,d=np.radians([q['ra'] for q in r]),np.radians([q['dec'] for q in r]); t=np.array([q['t'] for q in r]); e=np.maximum(3.,28./np.array([q['sn'] for q in r])); S.add(t,tp(t),L.uv(np.degrees(a),np.degrees(d)),np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],e,e,[f'T{q["day"]:.2f}' for q in r]); s=L.solve(S,np.array(y),t0,it=30); n=len(s['t']); m=np.array([str(x)[0]=='T' for x in s['lab']]); z=np.c_[s['res'][:n][m],s['res'][n:][m]]; h=np.hypot(*z.T); ok=h<max(4.,3*np.median(h)*1.2)
        if ok.all() or ok.sum()<4: break
        r=[q for q,o in zip(r,ok) if o]; y=s['y']
    return s,z,S
if __name__=='__main__':
    sid,sec=int(sys.argv[1]),int(sys.argv[2]); q=json.load(open(sys.argv[3] if len(sys.argv)>3 else TD+f'{-sid}_{sec}_1.json')); tb=q.get('tb',q.get('t0')); tp=T.tpos(tb-30,tb+30); P0=L.Q.planets(tb); vs=L.Q.planets(tb+.5)[0]-L.Q.planets(tb-.5)[0]; y=np.array(q['y'])+(0 if 'C' in q else np.r_[P0[0],vs]); t0=tb; lo0,hi0=T_=(sys.argv[4:6] if len(sys.argv)>5 else (-27,27)); lo0,hi0=float(lo0),float(hi0)
    LAST=-1
    for W,step in ((1,.5),(1,.5),(2,.5),(4,.5),(8,1.),(14,1.),(27,1.))[3 if 'C' in q else 0:]:
        R=pieces(y,t0,tb,sec,max(-W,lo0),min(W,hi0),step,tp); s,z,S=joint(sid,R,y,t0,tp); y=s['y']; g=[r for r in R if r['sn']>5]; print('W',W,'pieces',len(R),'S/N>5',len(g),'days %.1f to %.1f'%(min(r['day'] for r in g),max(r['day'] for r in g)) if g else '',L.show(s),'rms of TESS residuals (errors) %.2f'%np.sqrt((z**2).mean()),flush=True)
        json.dump(dict(id=sid,sector=sec,y=s['y'].tolist(),t0=t0,C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof'],pieces=R),open(TD+f'orb_{-sid}.json','w'))
        if W>=4 and len(R)==LAST: break
        LAST=len(R)
    print([(round(r['day'],1),round(r['sn'],1),round(r['dx'],1),round(r['dy'],1),round(r['T'],1)) for r in R])
