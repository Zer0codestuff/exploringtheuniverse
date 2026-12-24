"""Goal J, FROZEN MODEL. Baseline: G < 16, star chi2 < 3, distance 45 arcsec to 1 deg, |across| > 30 arcsec, 20 s spline and across slope per passage; columns main, flattening, instantaneous position, halo 1/b and 1/b^2 (same sign on both sides),
pull towards the planet growing with faintness 10^(0.4 (G-15)) (b/60)^-2. Statistical error: scatter between passages. Systematic: rms shift of the listed variants. Blinded until --open.
Usage: jup_final.py [--open]"""
import sys;sys.path[:0]=['programs/dynamics'];from jup_real import *
OPEN='--open' in sys.argv;sec=json.load(open(D+'secret.json')) if OPEN else None
def cols(h):
    b=h.b.values/60;m=h.main.values;return [m,h.quad.values,h.inst.values,1/b,1/b**2,-10**(.4*(np.clip(h.g.values,10,17)-15))*h['al'].values/h.b.values/b**2]
if __name__=='__main__':
    d=load();res={}
    if OPEN:
        for p in sec:
            k=d.planet==p;d.loc[k,'y']-=sec[p][0]*d.main[k]+sec[p][1]*d.quad[k]+sec[p][2]*d.inst[k]
    for p,g in d.groupby('planet'):
        g=g.sort_values(['pas','jd']).reset_index(drop=True);base=lambda h,kn=20.,bm=45,C=cols:fit(h,C(h),kn=kn,bmin=bm);c30=g.ac.abs()>30;h=g[c30];B=base(h);x,f,e,P=B
        print(p,'transits',len(h),'passages',len(P));print('  main, flattening, instantaneous position, halo1 [mas], halo2, pull:');show('BASELINE',B,1 if OPEN else 1);ref=x[[0,2]]
        V={'|across|>15':(g[g.ac.abs()>15],{}),'|across|>45':(g[g.ac.abs()>45],{}),'b>60':(h,dict(bm=60)),'b>90':(h,dict(bm=90)),'b<1800':(h[h.b<1800],{}),'knots 10':(h,dict(kn=10.)),'knots 40':(h,dict(kn=40.)),'no pull term':(h,dict(C=lambda h:cols(h)[:5])),'no halo terms':(h,dict(C=lambda h:cols(h)[:3])),
           'no flattening':(h,dict(C=lambda h:[v for i,v in enumerate(cols(h)) if i!=1])),'G<15':(h[h.g<15],{}),'G>12':(h[h.g>12],{}),'chi2<1.5':(h[h.chi2<1.5],{}),'telescope 1':(h[h.fov==0],{}),'telescope 2':(h[h.fov==1],{}),'before mid 2017':(h[h.yr<2017.5],{}),'after mid 2017':(h[h.yr>=2017.5],{}),
           'ahead':(h[h['al']>0],{}),'behind':(h[h['al']<0],{}),'across +':(h[h.ac>0],{}),'across -':(h[h.ac<0],{})}
        for nm,(z,kw) in V.items():
            r=base(z,**kw);i=[0,1] if nm=='no flattening' else [0,2];dx=r[0][i]-ref;ee=r[2][i];ds=np.sqrt(abs(ee**2-e[[0,2]]**2));print(f'   {nm:18s} n {len(z):8d} shift main {100*dx[0]:+.2f} (error {100*ee[0]:.2f}, expected change {100*ds[0]:.2f})  position {100*dx[1]:+.1f} ({100*ee[1]:.1f}, {100*ds[1]:.1f})',flush=True);res[p,nm]=(dx,ds)
        lb=np.log(h.b.values/120);C=cols(h);w=(h.main.values,);r=fit(h,C+[-h.main.values*lb],bmin=45);print('   power of the distance: 1 %s +- %.4f'%('%+.4f'%r[0][-1] if OPEN else '(hidden)',r[2][-1]))
