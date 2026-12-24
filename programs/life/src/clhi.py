"""21 cm spectra (EBHIS/GASS = HI4PI) from the profile tool of the Bonn group, one position per call, cached. Usage: from clhi import hi"""
import requests,re,os,io,time,numpy as np
from astropy.coordinates import SkyCoord
D="data/life/dusty/cloud/"; os.makedirs(D,exist_ok=True); U="https://www.astro.uni-bonn.de/hisurvey/AllSky_profiles/"
def hi(ra,dec):
    f=f"{D}hi_{ra:.3f}_{dec:+.3f}.npy"
    if os.path.exists(f): return np.load(f)
    for t in range(4):
        try:
            g=SkyCoord(ra,dec,unit="deg").galactic; l_,b_=f"{g.l.deg:.4f}",f"{g.b.deg:.4f}"; requests.post(U+"index.php",data=dict(coordinates="lb",ral=l_,decb=b_,beam="0.2",ebhis="ebhis",gass="gass",search="Search"),timeout=90); t_=requests.get(U+f"download.php?ral={l_}&decb={b_}&csys=0&beam=0.200",timeout=90).text; o={}; k=None
            for l in t_.splitlines():
                p=l.split()
                if l.startswith("%%") or l.startswith("#") or not p: k=l if ("EBHIS" in l or "GASS" in l or "LAB" in l) else k; continue
                try: v=[float(x) for x in p]
                except ValueError: continue
                o.setdefault(k,[]).append(v[:2])
            open(f[:-4]+".txt","w").write(t_); o={x:np.array(y) for x,y in o.items() if len(y)>100}; return o
        except requests.RequestException as e: time.sleep(5)
if __name__=="__main__":
    for n,a,b in(("star",236.969,-1.499),("L183",238.54,-2.87),("L134",238.40,-4.60)):
        o=hi(a,b); print(n,{k:v.shape for k,v in o.items()})
        for k,v in o.items():
            for x in np.arange(-10,12,1.): print("%.0f:%.1f"%(x,np.interp(x,v[:,0],v[:,1])),end=" ")
            print()
