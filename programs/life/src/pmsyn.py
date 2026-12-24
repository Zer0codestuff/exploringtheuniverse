"""Proposal B: equivalent width per abundance for weak lines of Tc I, Pm II (and Sm II, Eu II as check) with PySME (LTE). Writes ew grid [mA] for a given abundance. Run with data/life/venv/bin/python"""
import logging; logging.disable(50)
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmlines import ALL
from pysme.sme import SME_Structure; from pysme.abund import Abund; from pysme.linelist.linelist import LineList; from pysme.synthesize import synthesize_spectrum
A=dict(Pm2=("Pm 2",61,2),Tc1=("Tc 1",43,1),Sm2=("Sm 2",62,2),Eu2=("Eu 2",63,2))
def ew(teff,logg,e,eps): a=raw(teff,logg,e,eps); return np.array(a)-np.array(raw(teff,logg,e,-9.))                 # minus the wings of hydrogen
def raw(teff,logg,e,eps):
    sp,z,ion=A[e]; o=[]
    for l,elow,gf in ALL[e]:
        d=pd.DataFrame(dict(species=[sp],wlcent=[l],gflog=[gf],excit=[elow/8065.54],lande=[1.],gamrad=[8.],gamqst=[-5.8],gamvw=[-7.6],depth=[.1],reference=[""],lulande=[1.],atom_number=[1.],ionization=[float(ion)],j_lo=[2.],e_upp=[elow/8065.54+12398.4/l],j_up=[2.],error=[.1],term_lower=[""],term_upper=[""]))
        s=SME_Structure(); s.teff,s.logg,s.monh,s.vmic,s.vmac,s.vsini=teff,logg,0.,1.2,0.,0.; ab=Abund.solar(); s.abund=ab; s.abund[sp.split()[0]]=eps; s.linelist=LineList(linedata=d,lineformat="short",medium="air"); s.wave=np.linspace(l-.4,l+.4,161); s.atmo.source="marcs2012.sav" if teff<=7900 else "atlas12.sav"; s.atmo.method="grid"; s.atmo.geom="PP"; s.normalize_by_continuum=True; s.accwi,s.accrt=1e-4,1e-5; s=synthesize_spectrum(s); f=np.asarray(s.synth[0]); o.append(np.trapezoid(1-f,np.asarray(s.wave[0]))*1e3)
    return o
if __name__=="__main__":
    if len(sys.argv)==1: print("Sun Sm2 at 0.96",np.round(ew(5777,4.44,"Sm2",.96),2)); print("Pm at 1",np.round(ew(5777,4.44,"Pm2",1.),2)); print("Tc at 2",np.round(ew(5777,4.44,"Tc1",2.),2)); sys.exit()
    o=[]
    for lg in (4.4,2.5,1.0):
        for t in (3600,3900,4200,4600,5000,5400,5800,6200,6600,7000,7500,8000,8500,9000,10000):
            for e,eps in (("Pm2",1.),("Tc1",2.),("Sm2",.96)):
                try: w=ew(t,lg if t<7900 or lg>4 else 4.,e,eps)
                except Exception as x: print(t,lg,e,repr(x)[:90],flush=True); continue
                for q,v in zip(ALL[e],w): o.append(dict(teff=t,logg=lg,el=e,line=q[0],eps=eps,ew=v))
            print(t,lg,flush=True)
    pd.DataFrame(o).to_csv("data/life/pm/ew_grid.csv",index=False); print("DONE")
