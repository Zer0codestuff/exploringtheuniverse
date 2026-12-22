"""Error of the impulse of a flyby when the 8-node collocation step h is long compared with b/v (worst case and rms over the phase of the encounter in the step)."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np
c=(np.polynomial.legendre.leggauss(8)[0]+1)/2; w=np.polynomial.legendre.leggauss(8)[1]/2
def err(tau_h,nph=200):
    """tau_h=b/(v h). returns (rms, max) of |dv_num - dv_true|/dv_true, perpendicular and parallel parts together"""
    k=np.arange(-400,400); ph=(np.arange(nph)+.5)/nph; t=(k[None,:,None]+c[None,None,:]-ph[:,None,None]); r=(1+(t/tau_h)**2)**-1.5
    per=(w*r).sum((1,2))/tau_h/2; par=(w*r*t/tau_h).sum((1,2))/tau_h/2; tail=1-400/tau_h/np.sqrt(1+(400/tau_h)**2); e=np.hypot(per+tail-1,par); return np.sqrt((e**2).mean()),e.max()
X=np.logspace(-3,1,81); T=np.array([err(x) for x in X])
def rel(tau_h): return np.exp(np.interp(np.log(np.maximum(tau_h,1e-3)),np.log(X),np.log(np.maximum(T[:,0],1e-9))))
if __name__=='__main__':
    for x,(a,b) in list(zip(X,T))[::4]: print('b/(v h) %.4f  rms %.2e max %.2e | b at 5 km/s: h=2 %.5f au, h=8 %.5f au'%(x,a,b,x*2*5*86400/1.496e8,x*8*5*86400/1.496e8))
