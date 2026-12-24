import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmuves import *; from sklearn.metrics import roc_auc_score
m=pd.read_csv(D+"uves.csv"); Y=np.load(D+"uves_Y.npy").astype(float); ok=(W>4150)&(W<4500); H=[np.clip(y,0,1.3) for y in template()]
g=np.where(m.q>.55)[0]; Ts=[Y[i] for i in g]+H; add=np.zeros(len(m)); Y2=Y.copy(); qual=np.zeros(len(m))
for i in range(len(m)):
    b=max(((vel(Y[i],ok,Ts[t]) + (t,)) for t in range(len(Ts)) if t>=len(g) or g[t]!=i),key=lambda z:z[1]); add[i],qual[i]=b[0],b[1]; Y2[i]=np.interp(W*(1+b[0]/C),W,Y[i])
m["dv"]=add; m["q2"]=qual; print(m.sort_values("q2").to_string()); np.save(D+"uves_Y2.npy",Y2)
g=np.where(m.q2>.45)[0]; print("usable",len(g),m.Tc[g].value_counts().to_dict()); A=np.vstack([Y2[g]]+[h[None] for h in H]); SH=np.r_[0,[s*v for v in np.linspace(24,150,20) for s in(1,-1)]]; L=[l for l in ALL["Tc1"] if l[0]<4400]; R=np.zeros((len(g),len(SH),len(L)))
for i in range(len(g)):
    P=[j for j in range(len(A)) if j!=i]
    for a,(l0,_,_) in enumerate(L):
        for b,v in enumerate(SH):
            l=l0*(1+v/C); s=np.abs(W-l)<4; k=np.abs(W[s]-l)>.12; s0,s1=np.where(s)[0][[0,-1]]; X=A[:,s0:s1+1][P]; t=A[i,s0:s1+1]; mu=X[:,k].mean(1); B=X-mu[:,None]; Q=B[:,k]@B[:,k].T; Q+=np.eye(len(P))*(3e-2*np.trace(Q)/len(P)+1e-3); f=t[k].mean(); r=f+np.linalg.solve(Q,B[:,k]@(t[k]-f))@B-t; u=np.exp(-.5*((W[s]-l)/.06)**2)*(~k); R[i,b,a]=(r*u).sum()/(u*u).sum()*.06*np.sqrt(2*np.pi)*1000
s=strength(L,3300); s/=s.max(); sd=1.4826*np.median(np.abs(R[:,1:]-np.median(R[:,1:],1,keepdims=True)),1); w=s/sd**2; T=(R*w[:,None]).sum(2)/np.sqrt((w*w*sd**2).sum(1))[:,None]; o=m.loc[g].copy(); o["zTc"]=T[:,0]; o["sd"]=T[:,1:].std(1)
for a,l in enumerate(L): o[str(l[0])]=R[:,0,a].round(0)
print(o.sort_values("zTc",ascending=False).round(2).to_string()); print("AUC",roc_auc_score(o.Tc,o.zTc)); from scipy.stats import mannwhitneyu; print(mannwhitneyu(o.zTc[o.Tc==1],o.zTc[o.Tc==0],alternative="greater"))
