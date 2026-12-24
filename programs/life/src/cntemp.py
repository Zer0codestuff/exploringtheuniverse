"""CN red system template in the RVS band from the Brooke et al. (2014) line list as distributed by R. L. Kurucz (cnaxbrookek.asc): weak-line opacity at temperature T,
convolved with the RVS profile (FWHM 3 bins). Wavelengths converted from air to vacuum. File data/life/lines/cn.txt = lines between 844 and 872 nm."""
import numpy as np, rvsio as R
def vac(l):                                                   # nm, air -> vacuum (Ciddor form)
    s=1e3/l*1e-3*1e3; s2=(1e4/(l*10))**2; n=1+0.00008336624212083+0.02408926869968/(130.1065924522-s2)+0.0001599740894897/(38.92568793293-s2); return l*n
def template(T=5000.,fwhm=3.0,path=None):
    w,gf,E=[],[],[]
    for l in open(path or R.D+"lines/cn.txt"):
        w.append(float(l[:10])); gf.append(float(l[10:17])); E.append(min(abs(float(l[22:32])),abs(float(l[37:48]))))
    w=vac(np.array(w)); s=10**np.array(gf)*np.exp(-1.4388*np.array(E)/T); f=np.zeros(R.NB); x=(w-846)/.025; sg=fwhm/2.3548
    for a,b in zip(x,s):
        i=np.arange(max(0,int(a)-7),min(R.NB,int(a)+8)); f[i]+=b*np.exp(-.5*((i-a)/sg)**2)
    return f/f.std()
