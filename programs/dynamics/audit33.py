"""Audit of waste-heat-matched-to-missing-light: lithium, H-alpha and calcium of the dusty star in two LAMOST spectra, and the reach of the heat limits"""
import numpy as np;from astropy.io import fits
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
f,ax=plt.subplots(4,1,figsize=(12,13));W=((3920,3985),(6540,6590),(6690,6725),(5860,5925))
for o in('133604135','459504135'):
    h=fits.open(f'data/dynamics/l{o}.fits.gz');d=h[0].data if h[0].data is not None else None
    if d is not None and d.ndim==2:fl,iv,wl=d[0],d[1],d[2]
    else:t=h[1].data;fl,iv,wl=t['FLUX'][0],t['IVAR'][0],t['WAVELENGTH'][0]
    k=h[0].header;print(o,k.get('DATE-OBS'),k.get('CLASS'),k.get('SUBCLASS'),'z',k.get('Z'),'VACUUM',k.get('VACUUM'));wl=wl/(1+k['Z'])
    vac=lambda a:a*(1+2.735182e-4+131.4182/a**2+2.76249e8/a**4)
    def ew(c,hw,cont):
        c=vac(c);m=np.zeros(len(wl),bool)
        for a,b in cont:m|=(wl>c+a)&(wl<c+b)
        p=np.polyfit(wl[m]-c,fl[m],1);s=np.std(fl[m]/np.polyval(p,wl[m]-c));q=abs(wl-c)<hw;dw=np.gradient(wl)[q];r=1-fl[q]/np.polyval(p,wl[q]-c);return (r*dw).sum(),s*np.sqrt((dw**2).sum())
    for n,c,hw,ct in(('H-alpha',6562.8,8,((-40,-15),(15,40))),('Li I 6707.8',6707.8,4,((-14,-6),(6,9),(11,14))),('Ca I 6717.7',6717.7,4,((-7,-5),(5,14))),('Ca I 6439',6439.1,5,((-10,-6),(6,9))),('Na D',5892.9,8,((-40,-20),(20,40))),('[O I] 6300',6300.3,4,((-14,-6),(6,14))),('He I 5876',5875.6,4,((-14,-6),(6,9)))):
        e=ew(c,hw,ct);print(f'   {n:12s} EW {e[0]:+.2f} +- {e[1]:.2f} A (positive = absorption)')
    for a,(lo,hi) in zip(ax,W):q=(wl>lo)&(wl<hi);a.plot(wl[q],fl[q]/np.median(fl[q]),label=o)
for a,c in zip(ax,((3934.8,3969.6),(6564.6,),(6709.7,6719.5),(5891.6,5897.6))):
    for x in c:a.axvline(x,c='grey',ls=':')
    a.legend()
plt.savefig('data/dynamics/audit33.png',dpi=70)
