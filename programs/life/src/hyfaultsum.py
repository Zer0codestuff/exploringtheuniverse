"""Fault test: how often a molecule 'appears' when the pattern of K2-18 b (or TOI-732 c, TOI-270 d) is put into other planets. Table per planet."""
import glob,os,numpy as np
from scipy.stats import beta
C={}
for f in sorted(glob.glob("data/life/jw/fault/*.npz")):
    if "patterns" in f: continue
    z=np.load(f); L=z["L"]; c=list(z["case"]); G=list(z["gas"]); C[os.path.basename(f)[:-4]]=({x:(L[i]>=2).any(1).mean() for i,x in enumerate(c)},{x:(L[i][:,G.index(x.split()[1])]>=2).mean() for i,x in enumerate(c) if x.startswith("gas")},float(z["err"]),dict(zip(c,z["rms"])),z["ess"].min(),{x:(L[i][:,G.index("DMS")]>=2).mean() if "DMS" in G else np.nan for i,x in enumerate(c)})
n=list(C); print("%-14s"%"case",*["%-13s"%x[:13] for x in n]); print("%-14s"%"error ppm",*["%-13.0f"%C[x][2] for x in n])
for k in ["none"]+[f"{a} x{s}" for a in("ppm","noise","counts","depth") for s in(.5,1,2)]+["smooth x1","shift +3","shift -3","T732 x1","T270 x1"]: print("%-14s"%k,*["%.2f (%3.0f ppm)"%(C[x][0][k],C[x][3][k]) for x in n])
for k in [f"gas {g} {v:g}" for g in("NH3","DMS","DMDS","C2H6","CH3Cl") for v in(1e-4,1e-3,1e-2)]: print("%-14s"%k,*["%-13s"%("%.2f"%C[x][1][k] if k in C[x][1] else "-") for x in n])
