import sys; sys.path.insert(0,'programs/solarsystem/src')
from joint import *
TT=setup(sys.argv[1]); T,T2,L,ref,G=TT; ids=[int(a) for a in sys.argv[3:]]; b=int(sys.argv[2]); rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; w=rec[np.isin(rec[:,1],ids)] if ids else rec[(rec[:,1]>0)&(rec[:,1]<131)&(rec[:,3]>0)]
print(len(w)); 
for s,m,q in objects(b,ids=[int(a) for a in w[:,0]]):
    r=w[w[:,0]==s][0]; o=mk(T.eph,q); d=G.get(int(r[1])); t0=time.time(); a=joint(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T2,L,G,d); t1=time.time(); g8=joint(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T2,L,G,d,force8=True); t2=time.time()
    if a is None: print('none'); continue
    h=a[8][0]; k=h[:,3]>=1; print(int(r[1]),'H',r[6],'Gaia rms z',np.round(np.median(np.abs(a[0]/a[1])),2),'hh',a[6],'ne',a[7],'nm',len(a[5]),'nobs',len(d),'np',len(h),'med R',np.round(np.median(h[:,4:6],axis=0),3),'MAD',np.round(1.48*np.median(np.abs(h[:,4:6]),axis=0),3),'t',round(t1-t0,2),round(t2-t1,2),'max diff8 mas',np.abs(a[0]-g8[0]).max().round(3),np.abs(a[8][0][:,4:6]-g8[8][0][:,4:6]).max()*1e3)
