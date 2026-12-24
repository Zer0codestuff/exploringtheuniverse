"""Proposal B, step 5: from equivalent widths to grams. Mixed mass of the outer layer against temperature: table 2 of arXiv:2612.32630 (dwarfs)."""
import numpy as np,pandas as pd; D="data/life/pm/"; MS=1.989e33
TM=[(3500,-.46),(4500,-1.25),(5777,-1.71),(6250,-2.50),(8000,-5.24),(9500,-5.14)]
_g=pd.read_csv(D+"ew_grid.csv")
def per_abundance(el,line,teff,logg=4.4):
    """EW [mA] at log eps = 0 in the weak line limit"""
    q=_g[(_g.el==el)&(abs(_g.line-line)<.02)]; q=q[q.logg==min(q.logg.unique(),key=lambda x:abs(x-logg))].sort_values("teff"); return np.exp(np.interp(teff,q.teff,np.log(np.maximum(q.ew,1e-5))))/10**q.eps.iloc[0]
def logmix(t): a=np.array(TM); return np.interp(t,a[:,0],a[:,1])
def grams(eps,A,teff,X=.74): return 10**(eps-12)*10**logmix(teff)*MS*X/1.6726e-24*A*1.6605e-24
if __name__=="__main__":
    for t in(4500,5000,5777,6250,7000,8000):
        for el,l,A,hl in(("Pm2",4186.03,145,17.7),("Tc1",4031.63,98,4.2e6)):
            w=per_abundance(el,l,t); e=np.log10(1.8/w); g=grams(e,A,t); print(t,el,"mA at eps 0: %.3f"%w,"1.8 mA = log eps %.2f"%e,"%.1e tonnes"%(g/1e6),"to keep it up %.1e t/yr"%(g/1e6*np.log(2)/hl),"world spent fuel Tc 450 t: x %.1e"%(g/1e6/450))
