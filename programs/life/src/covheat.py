"""Search 4, heat. A cover that takes a fraction f of the light and gives it back as a black body of temperature T adds to WISE W3 and W4.
excess(f,T,teff) = flux ratio (cover / visible star) in W1, W3, W4. Star = black body scaled in W1 (good to 10% at 12 micron for K dwarfs)."""
import numpy as np
from scipy.integrate import trapezoid as tz
BAND=dict(w1=(2.8,3.9),w2=(4.0,5.3),w3=(7.5,16.5),w4=(20.,27.5))                                  # micron, flat
def B(l,T): return 1/l**5/np.expm1(14387.77/(l*T))                                                # per wavelength
def frac(T,b): l=np.linspace(*BAND[b],200)[:,None]; T=np.atleast_1d(np.asarray(T,float)); return np.squeeze(tz(B(l,T)*l,l,axis=0)/(np.pi**4/15*(T/14387.77)**4))    # photon-weighted, per unit bolometric flux
def excess(f,T,teff,b): return f/(1-f)*frac(T,b)/frac(teff,b)
def tmin(f,teff,mag3=0.15,mag4=0.5):
    """lowest temperature at which the cover would be visible as an excess of mag3 in W3 or mag4 in W4 (single dust temperature, isotropic)"""
    T=np.geomspace(20,1500,300); x3=2.5*np.log10(1+excess(f,T,teff,"w3")); x4=2.5*np.log10(1+excess(f,T,teff,"w4")); v=(x3>mag3)|(x4>mag4); return T[v].min() if v.any() else np.nan, T[v].max()
if __name__=="__main__":
    for f in(.05,.1,.2,.3,.5,.7,.9): print(f,"visible between K",[round(float(x)) for x in tmin(f,5000)],"W3 excess mag at 300 K %.2f"%(2.5*np.log10(1+excess(f,300,5000,"w3"))),"at 100 K %.3f"%(2.5*np.log10(1+excess(f,100,5000,"w3"))),"W4 at 100 K %.2f"%(2.5*np.log10(1+excess(f,100,5000,"w4"))))
