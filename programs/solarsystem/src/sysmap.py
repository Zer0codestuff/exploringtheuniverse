"""Origin of the smooth background A2: DR4-only projection, and refits with parts of the ground data. sysmap.py gaia | refit STEP | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,time,glob,famsys as S,famlook as L; from final import load
MD='+ node, perihelion'; OUT='data/solarsystem/fam/sysmap.npz'
def lam(m,y,s):
    ok=np.isfinite(y)&np.isfinite(s)&(s>0); z=y[ok]/s[ok]; w=1/s[ok]**2; k=1.4826*np.median(np.abs(z-np.median(z))); g=np.abs(z)<5*k; w=w[g]/k**2; m_,y_=m[ok][g],y[ok][g]; return (w*m_*y_).sum()/(w*m_*m_).sum(),1/np.sqrt((w*m_*m_).sum()),k
def bg():
    b=S.back(L.FIRST); b['pat']=S.predict(S.fit(b,MD),b,MD); c,g,K=load(); return b.join(c.drop_duplicates('num').set_index('num')[['A2g','eA2g','rep']],on='num')
VAR=['all','gaia only','before 2010','after 2010','RA only','Dec only','PS1 F51 F52','Catalina G96 703 V06','ATLAS','LINEAR 704','other stations','north dec>15','south dec<-5','after 2018','Gaia star catalogue','older catalogues','older cat, after 2010']
GC=[b'U',b'V',b'W',b'X',b'Y',b'Z']   # MPC codes of the Gaia catalogues
GR=None
def near(num,h):
    """declination (deg) and star catalogue code of the observation closest in time (same station if there is one) to each normal point"""
    global GR
    if GR is None:
        from joint import OBS; GR=(np.memmap('data/solarsystem/mpcbulk/obs.bin',OBS,mode='r'),np.load('data/solarsystem/mpcbulk/obs.bin.idx.npy'))
    o=np.array(GR[0][GR[1][num]:GR[1][num+1]]); o=o[np.argsort(o['t'])]; de=np.interp(h[:,0],o['t'],o['de']/3.6e6); c=np.empty(len(h),'S1')
    for st in np.unique(h[:,1]):
        q=o[o['st']==int(st)]; i=np.flatnonzero(h[:,1]==st); j=np.clip(np.searchsorted(q['t'],h[i,0]),0,len(q)-1); j2=np.maximum(j-1,0); c[i]=np.where(np.abs(q['t'][j]-h[i,0])<np.abs(q['t'][j2]-h[i,0]),q['cat'][j],q['cat'][j2])
    return de,c
if __name__=='__main__':
    mode=sys.argv[1]; b=bg()
    if mode=='gaia': 
        for nm,q in [('all zones',b)]+[('zone %d'%k,b[np.digitize(b.ap,S.ZE)==k]) for k in range(1,5)]+[('H<15',b[b.H<15]),('H>=15',b[b.H>=15])]: print('%-10s lambda DR4 only %.3f +- %.3f (scatter scale %.2f)'%(nm,*lam(q.pat.values,q.A2g.values,q.eA2g.values)))
    if mode=='refit':
        import jlib as J; from joint import code; st=int(sys.argv[2]); b=b[(b.rep==0)].iloc[::st]; want=dict(zip(b.num,b.bin)); rows=[]; t0=time.time(); C=lambda *a:[code(x) for x in a]
        sets={'PS1 F51 F52':C('F51','F52'),'Catalina G96 703 V06':C('G96','703','V06'),'ATLAS':C('T05','T08','M22','W68'),'LINEAR 704':C('704')}; named=sum(sets.values(),[])
        for bi in sorted(b.bin.unique()):
            B=J.Bin(int(bi)); num=B.rec[:,1].astype(int)
            for i in np.flatnonzero([want.get(n,-1)==bi for n in num]):
                try:
                    d=B.get(i); p=J.fit(d); h=d['h']; t=h[:,0]; s=h[:,1].astype(int); r=d['rec']; V=[]
                    y=2010+t/365.25; D,cat=near(int(num[i]),h)
                    M={'all':t>-1e9,'gaia only':t>1e9,'before 2010':y<2010,'after 2010':y>=2010,'RA only':t>-1e9,'Dec only':t>-1e9,'other stations':~np.isin(s,named),'north dec>15':D>15,'south dec<-5':D<-5,'after 2018':y>=2018,'Gaia star catalogue':np.isin(cat,GC),'older catalogues':~np.isin(cat,GC),'older cat, after 2010':~np.isin(cat,GC)&(y>=2010),**{k:np.isin(s,v) for k,v in sets.items()}}
                    o=[num[i]]
                    for v in VAR:
                        k=p.gk&M[v]
                        if v!='gaia only' and k.sum()<5: o+=[np.nan,np.nan]; continue
                        q=J.Prob(d,gkeep=k,trkeep=p.tk); q.scale_gaia(p.f)
                        if v in ('RA only','Dec only'):
                            n0,n1=q.nG,q.nG+q.ngp; j=slice(n1,None) if v=='RA only' else slice(n0,n1); q.sig[j]=1e4; q.b[j]=0
                        c,e,_,_=q.solve(q.Ang[:,1:2]); o+=[c[-1],e[-1]]
                    rows.append(o)
                except Exception as ex: print('fail',num[i],repr(ex)[:80],flush=True)
            print(bi,len(rows),round(time.time()-t0),flush=True); np.savez(OUT,x=np.array(rows))
    if mode=='read':
        x=np.load(OUT)['x']; q=pd.DataFrame(x,columns=['num']+[a+k for a in VAR for k in ('','_e')]).merge(b[['num','pat','ap','e','inc','H']],on='num'); print(len(q))
        for v in VAR: print('%-22s n %6d  lambda %.3f +- %.3f (scale %.2f)'%(v,np.isfinite(q[v]).sum(),*lam(q.pat.values,q[v].values,q[v+'_e'].values)))
