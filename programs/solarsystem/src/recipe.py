"""The recipe: error of a reported position caused by reference stars kept at their catalogue places. offset = -0.93 * mu(RA, Dec) * (t - T0), mu = mean Gaia motion of the stars G 15 to 17 (NSIDE 16 table).
Subtract it from the reported RA cos Dec and Dec. Affected: ATLAS (label V, T0 2015.5); P07 (V, T0 2000); G96 and 703 (label q, T0 2000); D29 (q, until 2021); J43 (q, u)."""
import numpy as np; from astropy_healpix import healpy as hp
K=.93; _F=None
def cd(s): d=lambda c:(ord(c)-48 if c.isdigit() else ord(c)-55); return (d(s[0])*36+d(s[1]))*36+d(s[2])
RULE=[(('T05','T08','M22','W68','R17'),'V',2015.5,2100.),(('P07',),'V',2000.,2100.),(('G96','703'),'q',2000.,2100.),(('D29',),'q',2000.,2021.),(('J43',),'qu',2000.,2100.)]
def offset(st,cat,y,ra,de):
    """st: station codes as numbers (cd), cat: ord of the label, y: year, ra, de in rad. Returns arcsec (RA cos Dec, Dec)"""
    global _F
    if _F is None: _F=np.load('data/solarsystem/pm/starfield.npy')
    dt=np.zeros(len(y))
    for S,c,T0,end in RULE: q=np.isin(st,[cd(s) for s in S])&np.isin(cat,[ord(a) for a in c])&(y<end)&(y>(2018.4 if T0>2010 else 0)); dt[q]=y[q]-T0
    return -K*_F[hp.ang2pix(16,np.pi/2-de,ra%(2*np.pi),nest=True)]*dt[:,None]/1e3
