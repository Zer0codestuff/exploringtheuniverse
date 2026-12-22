import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,atlas as A,total as TT; from joint import code; from astropy_healpix import healpy as hp
f=np.load('data/solarsystem/pm/starfield.npy'); d=A.load(); d['Z']=TT.total(d); A.pmat=lambda ra,de,M,ns=16:M[hp.ang2pix(16,np.pi/2-np.radians(de),ra,nest=True)]
S=lambda *a:np.isin(d['st'],[code(s) for s in a]); E=np.arange(2000,2027.1,1.)
for nm,ss,c in (('P07 V',('P07',),'V'),('W84 X',('W84',),'X'),('D29 q',('D29',),'q'),('I41 U',('I41',),'U'),('I41 N',('I41',),'N'),('J43 q',('J43',),'q'),('703 q',('703',),'q'),('G96 q',('G96',),'q'),('ATLAS V',('T05','T08','M22','W68'),'V')):
    q=S(*ss)&(d['cat']==ord(c)); print(nm,'free epoch, one constant: factor %.2f(%.2f) zero %.1f(%.1f)'%TT.fit(d,q,f,(0,1),True)[:4],'| no constant: factor %.2f(%.2f) zero %.1f(%.1f)'%TT.fit(d,q,f,(0,1))[:4]); y=A.years(d,q,f,(0,1),E); print('   years missing:',' '.join('%.1f:%.1f(%.1f)'%tuple(v) for v in y if np.isfinite(v[0])),flush=True)
