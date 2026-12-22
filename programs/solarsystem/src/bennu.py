"""Bennu (101955), known from OSIRIS-REx: A2 from the ground CCD positions alone with our pipeline, without and with the position corrections of sysbias.py."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,subprocess,re; import joint as Q,jlib as J,sysbias as B; from fit import objects,mk
D='data/solarsystem/bennu/'; NUM=101955
def data():
    L=json.load(open(D+'mpc.json'))[0]['OBS80'].split('\n'); L=[('A1955'+l[5:]) for l in L if len(l)>=80]; ids=np.zeros(4000000,'u1'); ids[NUM]=1; ids.tofile(D+'ids.bin'); r=subprocess.run(['programs/solarsystem/bin/obs80',D+'ids.bin',D+'obs.bin'],input='\n'.join(L)+'\n',text=True,capture_output=True); print(r.stderr.strip()); o=np.fromfile(D+'obs.bin',Q.OBS); return o[np.argsort(o['t'])]
def state():
    t=open(D+'hz.txt').read(); t=t[t.index('$$SOE'):t.index('$$EOE')]; v=[float(a) for a in re.findall(r'=\s*(-?\d\.\d+E[+-]\d+)',t)]; return np.array(v[:3]),np.array(v[3:6])
if __name__=='__main__':
    ob=data(); x,v=state(); tg=2672.; T,T2,L,ref,G=Q.setup(); q=next(iter(objects(0)))[2]; o=mk(T.eph,q); ix=np.zeros(NUM+2,int); ix[NUM+1]=len(ob); B._o=(ob,ix); ob=ob[np.isfinite(G.par[ob['st'],0])&(ob['t']>Q.T0+30)]; _,k=np.unique(np.c_[np.round(ob['t']*1e5),ob['st']],axis=0,return_index=True); ob=ob[k]; ng=np.zeros(3); X=np.load(B.D+'offsets.npz')['X']
    for it in range(4):
        R,sg,P,geo,nu,cols,hh,ne,gr=Q.joint(o,x.copy(),v.copy(),tg,NUM,T,T2,L,G,ob,ng=ng); h,gp=gr; rec=np.zeros(20); rec[1]=NUM; rec[6]=20.2; rec[9]=tg; rec[10:13]=x; rec[13:16]=v; nm=len(cols)
        d=dict(rec=rec,num=NUM,H=20.2,R=R,sg=sg.astype(float),P=np.c_[P[:,:9],P[:,-1]].astype(float),geo=geo,nu=np.zeros(len(nu),int),g=np.zeros(len(nu)),tid=o.tid,mc=np.array([(0,)+c for c in cols]).reshape(-1,6)[:,1:],h=h,gP=gp[:,:,:9].astype(float),M=P[:,9:9+nm].astype(float),gM=gp[:,:,9:9+nm].astype(float))
        out=[]
        for lab in ('as reported','corrected'):
            if lab=='corrected': h2=h.copy(); c_=B.corr(NUM,h,X); h2[:,4:6]-=c_; d=dict(d,h=h2)
            p=J.fit(d,gaia=False); c,e,r,_=p.solve(p.Ang[:,1:2]); chi=(r**2).sum()/max(1,2*p.ngp-7); out.append((ng[1]*1e13+c[-1],e[-1],chi,p.ngp,p.ngdrop))
            if lab=='as reported': cs=c
        print('iter',it,'step',hh,'normal points',len(h),'mass columns',nm,' | '.join('%s A2 %.3f +- %.3f chi2/dof %.2f used %d dropped %d'%((l,)+a) for l,a in zip(('as reported','corrected'),out)),'rms of the correction %.0f mas'%(1e3*np.sqrt((c_**2).mean())),flush=True)
        x=x+cs[:3]*1e-7; v=v+cs[3:6]*1e-9; ng=ng+np.array([0,cs[-1]*1e-13,0])
    y=2010+h[:,0]/365.25; print('years',y.min(),y.max(),'OSIRIS-REx (Farnocchia et al. 2021): -0.461 (1e-13 au/d2)')
