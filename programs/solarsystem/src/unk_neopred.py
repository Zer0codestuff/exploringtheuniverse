"""Orbit, size and predicted path with errors of the near-Earth body. unk_neopred.py ORBIT.json [days ...]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_near as N,unk_link as L; ph=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22))
def load(f): s=json.load(open(f)); return {**s,'y':np.array(s['y']),'C':np.array(s['C'])}
def clones(s,n=400): return np.random.default_rng(0).multivariate_normal(np.zeros(6),s['C'],n,method='svd')*L.ST+s['y']
def geo(X,t):
    P=L.Q.planets(t); v=X-P[3]; r=np.linalg.norm(v,axis=1); h=np.linalg.norm(X-P[0],axis=1); R=np.linalg.norm(P[3]-P[0]); al=np.arccos((r*r+h*h-R*R)/(2*r*h)); return v/r[:,None],r,h,al,(P[0]-P[3])/R
if __name__=='__main__':
    s=load(sys.argv[1]); tb=s['t0']; print({a:round(float(b),4) for a,b in N.full(s).items()}); Y=clones(s); D_=[float(x) for x in sys.argv[2:]] or list(np.arange(4,61,2)); X0=Y[:,:3]; u,r,h,al,_=geo(X0,tb); H=(20.04-5*np.log10(r*h)-ph(al)).mean(); print('H %.2f, diameter m for albedo .05 .15 .4:'%H,[round(1329e3/np.sqrt(p)*10**(-H/5)) for p in (.05,.15,.4)])
    for t in tb+np.array(D_):
        X=L.Q.prop(tb,Y,np.zeros((len(Y),3)),np.array([t]))[0,:,:3]; u,r,h,al,sun=geo(X,t); m=u.mean(0); m/=np.linalg.norm(m); print('%+.0f'%(t-tb),(pd.Timestamp('2010-01-01')+pd.Timedelta(days=t)).strftime('%Y-%m-%d'),'RA %.2f Dec %.2f'%(np.degrees(np.arctan2(m[1],m[0]))%360,np.degrees(np.arcsin(m[2]))),'spread deg %.2f'%np.degrees(np.sqrt((np.linalg.norm(u-m,axis=1)**2).mean())),'dist %.4f +- %.4f'%(r.mean(),r.std()),'V %.1f elong %.0f'%((H+5*np.log10(r*h)+ph(al)).mean(),np.degrees(np.arccos(np.clip(m@sun,-1,1)))))
    T=tb+np.arange(5,45,.25); X=L.Q.prop(tb,Y,np.zeros((len(Y),3)),T)[:,:,:3]; r=np.linalg.norm(X-np.array([L.Q.planets(t)[3] for t in T])[:,None],axis=2); j=r.argmin(0); print('closest to the Earth %.4f +- %.4f au on day %.1f +- %.1f'%(r.min(0).mean(),r.min(0).std(),(T[j]-tb).mean(),(T[j]-tb).std()))
