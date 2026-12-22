"""Build the station table (night scatter, seasonal bias, offset per 3-year interval, both coordinates) from stres.npy -> cat/stmod.npy (50000,12,6)"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np
R=np.load('data/solarsystem/cat/stres.npy'); mad=lambda x:1.4826*np.median(np.abs(x-np.median(x))); M=np.zeros((50000,12,6)); M[:]=(.45,.45,.25,.25,0,0)
for u in np.unique(R[:,0]):
    g=R[R[:,0]==u]; 
    if len(g)<60: continue
    s=J.STN[int(u)]; q=np.clip(np.floor((g[:,1]+5480)/1096),0,11).astype(int); code=J.uncode(int(u)); nn=np.median(g[:,5]); isT=code in J.ST
    for k in range(12):
        h=g[q==k]; h=h if len(h)>=150 else g
        for c in range(2):
            t=max(.02,mad(h[:,2+c])); b0=s[1+c]; m=np.hypot(s[0]/np.sqrt(nn),b0) if isT else 1; b=t*b0/m if isT else .6*t; M[int(u),k,c]=np.sqrt(max(t*t-b*b,.01**2)*nn); M[int(u),k,2+c]=b; M[int(u),k,4+c]=np.median(h[:,2+c])+s[3+c]
np.save('data/solarsystem/cat/stmod.npy',M.astype('f4')); print((M[:,0,0]!=.45).sum(),'stations'); 
for c in ('F51','T05','704','703','G96'): print(c,M[J.code(c)].round(3)[[2,5,8,10]].tolist())
