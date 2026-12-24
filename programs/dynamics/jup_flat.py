"""Goal J, flattening of Jupiter as a lens. Frozen rule in LOG.md. Position of the lens fixed (retarded), strength m free (known to 0.2 per cent from the other stars), stars beyond 20 arcsec, columns behind the planet cut
(|across| < 30 arcsec after it, < 15 arcsec before it), transit error scaled by its own scatter between CCDs. Without --open only errors are printed (the secret is subtracted in both cases, otherwise it pushes the closest transits over the outlier limit). Error: formal (one transit carries most of the weight, a scatter between passages means nothing)."""
import sys;sys.path[:0]=['programs/dynamics'];from jup_real import *
OPEN='--open' in sys.argv;d=load();d=d[d.planet=='jupiter'].sort_values(['pas','jd']);d['sig']=np.sqrt(d.sig**2+d.sg.astype(float)**2*np.clip(d.chi2,1,3)*(np.maximum(1,.01*np.exp(d.x.astype(float)/25))-1))
s=json.load(open(D+'secret.json'))['jupiter'];d['y']-=s[0]*d.main+s[1]*d.quad+s[2]*d.inst
def C(h,mod):
    b=h.b.values/60;m,q=h.main.values,h.quad.values;f=10**(.4*(np.clip(h.g.values,10,17)-15));o=h['al'].values/h.b.values;c=[q]
    if 'M' not in mod:c+=[m]
    if 'P' in mod:c+=[h.inst.values]
    if '0' not in mod:c+=[1/b,1/b**2,-f*o/b**2]
    if 'B' in mod:c+=[1/b**3,-f*o/b**3]
    if 'O' in mod:c+=[-o/b**2]          # pull that does not depend on the brightness of the star
    return c
base=((d.ac.abs()>30)|((d['al']<0)&(d.ac.abs()>15)))&(d.b>20);t=int(d.sid[(d.b<28)&(d.g<13)].iloc[0])
for nm,k,mod in(('A baseline',base,'A'),('B steeper halo added',base,'B'),('O pull equal for all stars added',base,'O'),('BO both',base,'BO'),('no halo',base,'0'),('strength fixed to 1',base,'AM'),('position free',base,'AP'),('b < 1200',base&(d.b<1200),'A'),('knots 10',base,'A'),('knots 40',base,'A'),('b > 25',base&(d.b>25),'A'),('all columns',d.b>20,'A'),('without the target star',base&(d.sid!=t),'A')):
    h=d[k];x,f,e,P=fit(h,C(h,mod),kn={'knots 10':10.,'knots 40':40.}.get(nm,20.));print(f'  {nm:34s} n {len(h)} flattening term',('%+.2f'%x[0]) if OPEN else '(hidden)','+- %.2f'%f[0],'| halo at 27.5 arcsec [micro-arcsec]:',' '.join((f'{1e3*x[i]*2.18**p:+.0f}' if OPEN else '')+f'+-{1e3*f[i]*2.18**p:.0f}' for i,p in ((((1 if "M" in mod else 2),1),((2 if "M" in mod else 3),2)) if '0' not in mod and 'P' not in mod else ())))
import importlib;from jup_fit import solve
g=d[base&(d.pas==d.pas[(d.sid==t)&(d.b<28)].iloc[0])];tt=(g.jd.values-g.jd.values[0])*86400;j=int(np.flatnonzero(g.sid.values==t)[0]);k=np.arange(len(g))!=j;N=np.eye(len(g))[:,[j]]
M,V,n,c,x2=solve(tt,N,g.y.values,g.sig.values,g.ac.values,20.);r,s=V[0]/M[0,0],M[0,0]**-.5;m=g.main.values[j];q=g.quad.values[j];print(f'  target star at {g.b.values[j]:.2f} arcsec = {g.b.values[j]/g.rp.values[j]:.2f} radii: predicted along-scan bending {m:+.3f} (main) {q:+.3f} (flattening) mas; error of the transit {1e3*s:.0f} micro-arcsec',(f'leftover {1e3*r:+.0f} micro-arcsec, measured / predicted {1+r/(m+q):.4f} +- {s/abs(m+q):.4f}; against the main term alone: {1e3*(r+q):+.0f}' if OPEN else '(leftover hidden)'))
