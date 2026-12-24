"""Growth of -4164870404 from the coherent TESS detection (+-11 d, S/N 14.7): the best orbit is turned into three places (-9, 0, +9 d) with an error of 5 arcsec each (a quarter of a TESS pixel); then isolated tracklets (wide ellipse, a further tracklet needed, shifted nulls) and DECam images.
unk_tesspt.py ID SECTOR W itf SHIFT | img [MAXSIG]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,copy,unk_link as L,unk_imggrow as IG,unk_deep as DP; D=L.D; Q=L.Q
sid,sec,W,mode=int(sys.argv[1]),sys.argv[2],sys.argv[3],sys.argv[4]
def base(sid):
    j=json.load(open(D+f'tesstrk/{-sid}_{sec}_{W}.json')); tb=j['tb']; P=Q.planets(tb); V=Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]; y=np.array(j['y'])+np.r_[P[0],V]; S=L.Set().gaia([sid]); t=tb+np.array([-9.,0.,9.]); o=np.array([Q.planets(x)[3] for x in t]); u,r=L.sky(y[None],tb,t,o); u=u[:,0]; e1=np.cross([0,0,1.],u); e1/=np.linalg.norm(e1,axis=1)[:,None]; S.add(t,o,u,e1,np.cross(u,e1),np.full(3,5.),np.full(3,5.),['T']*3); s=L.solve(S,y,tb,it=25); h=y[:3]-P[0]; R=np.linalg.norm(h); rho=r[1,0]; import unk_ztf as Z; al=np.degrees(np.arccos(np.clip(u[1]@h/R,-1,1))); s['H']=20.48-5*np.log10(R*rho)-Z.phase(al); return S,s
S,s=base(sid); print(L.show(s),'H %.2f'%s['H'],flush=True)
if mode=='itf':
    sh=float(sys.argv[5]); T=L.table(sh); tried=set()
    for w in (30,80,200,400,800,1600,3000):
        k=L.cand(s,T,w,{sid},9000.); k=k[~k.tid.isin(tried)&(k.st!='258')] if len(k) else k; nf=0; g=[]
        for _,r in k.iterrows():
            tried.add(r.tid); S2=copy.deepcopy(S); S2.ground(int(r.tid),shift=sh)
            try: z=L.solve(S2,s['y'],s['t0'],it=20)
            except Exception: continue
            if z['chi2']-s['chi2']>5*len(S2.t[-1]): continue
            nf+=1
            try: f,acc=L.grow([sid],shift=sh,verb=False,maxsig=200.,WW=(20,60,200,500,1200,2500,4500),init=(S2,z,{sid,r.tid},[(r.trk,r.st,r.t0-sh,r.dx,r.dy,r.smaj,r.smin,r.x2,r.mag)]))
            except Exception: continue
            g.append((len(acc),acc,f))
        print('window',w,'tried',len(k),'joint',nf,'further',sum(x[0]>1 for x in g),flush=True)
        for n,acc,f in sorted(g,key=lambda x:-x[0])[:3]: print('  ',n,[f'{a[0]}:{a[1]} {a[2]-s["t0"]:.0f}d {a[3]:.0f},{a[4]:.0f} ({a[5]:.0f}x{a[6]:.1f}) {a[8]:.1f}' for a in acc],L.show(f),flush=True)
else:
    IG.base=lambda sid:(S,dict(y=s['y'].tolist(),t0=s['t0'],H=s['H'],labels=['T'])); sys.argv.append('-redo'); IG.run(sid,float(sys.argv[5]))
