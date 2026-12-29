"""Goal 1, step 1: cross sections. ExoMolOP tables (R = 15000, TauREx format) are loaded one by one, cut to 0.6 to 13 micron, 9 temperatures and 6 pressures, and the big file is deleted.
Output data/life/jw/op/<gas>.npz: T, P (bar), nu (cm-1), x = log10 of cm2 per molecule [P, T, nu]."""
import sys,os,re,time,subprocess,numpy as np,requests; sys.path.insert(0,"data/life/jw/py"); import h5py
O="data/life/jw/op/"; os.makedirs(O,exist_ok=True); TT=np.array([100,200,300,400,600,900,1200,1700,2300.]); PP=np.array([1e-5,1e-4,1e-3,1e-2,1e-1,1.])
GAS="H2O CO2 CH4 CO NH3 H2S SO2 PH3 HCN C2H2 C2H4 CS OCS SO CH3Cl CH3F SO3 H2CO SiO N2O HNO3 H2O2 CS2 SiH4 H2CS O3 HCl PN AsH3 SiH2 PH HF NO SH NaH SiS TiO VO Na K FeH MgH AlO".split()
def main():
    for g in (sys.argv[1:] or GAS):
        if os.path.exists(O+g+".npz"): continue
        try:
            s=requests.get("https://www.exomol.com/api/",params=dict(molecule=g,datatype="opacity"),timeout=60).text; u=[x for x in re.findall(r'exomol\.com/db/[^"]*TauREx\.h5',s)]
            if not u: print(g,"no file",flush=True); continue
            f="data/life/jw/xsc/tmp_"+g+".h5"; r=subprocess.run(["curl","-s","-f","-L","--retry","4","-m","900","-o",f,"https://www."+u[0]])
            if r.returncode: print(g,"download failed",r.returncode,flush=True); continue
            with h5py.File(f,"r") as h:
                nu=h["bin_edges"][:]; p=h["p"][:]; t=h["t"][:]; a=np.searchsorted(nu,1e4/13.); b=np.searchsorted(nu,1e4/.6); ip=[int(abs(np.log(p)-np.log(x)).argmin()) for x in PP]; it=[int(abs(t-x).argmin()) for x in TT]; X=h["xsecarr"]; x=np.array([[X[i,j,a:b] for j in it] for i in ip]); un=str(h["p"].attrs.get("units"))
            np.savez(O+g+".npz",T=t[it],P=p[ip],nu=nu[a:b],x=np.log10(np.maximum(x,1e-60)).astype(np.float32),src=u[0]); os.remove(f); print(g,u[0],un,X if 0 else x.shape,"max",x.max(),flush=True)
        except Exception as e: print(g,repr(e)[:200],flush=True)
    print("DONE")
main()
