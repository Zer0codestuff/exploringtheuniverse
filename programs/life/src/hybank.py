"""Proposal A: the model spectra of K2-18 b (published recipe, 20,000 prior draws x 8 clouds) for the baseline and each of the 35 gases, once, so that any spectrum with any errors can be read quickly. Usage: hybank.py <k> <n>"""
import sys,os,time,numpy as np; sys.path.insert(0,"programs/life/src"); import safe,hydata as Dt; from hysim import R,bank
O="data/life/jw/bank/"; os.makedirs(O,exist_ok=True)
if __name__=="__main__":
    S=Dt.load(); a,b,y,e=S[[q for q in S if q[0]=="K2-18 b" and "JExoRES" in q[1]][0]]; k,n=int(sys.argv[1]),int(sys.argv[2])
    for j,g in enumerate([None]+R):
        f=O+(g or "base")+".npz"
        if j%n!=k or os.path.exists(f): continue
        t=time.time(); m,ok,H,dr=bank("K2-18 b",g,a,b); safe.savez(f,m=np.float32(m),ok=ok,H=np.float32(H),a=a,b=b); print(g,m.shape,round(time.time()-t),"s",flush=True)
    print("DONE")
