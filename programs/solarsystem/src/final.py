"""Census summary with the frozen thresholds: candidates and limits."""
import glob,numpy as np,pandas as pd
D='data/solarsystem/'; mad=lambda x:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
def flybad():
    """asteroids with a flyby so close that the integrator step leaves a wrong kick above 5 um/s (geometry only, quaderr.py); cached per bin"""
    import os,sys; sys.path.insert(0,'programs/solarsystem/src'); import quaderr as Q, ephem as E; out=set()
    for d in ('joint','rep'):
        for f in sorted(glob.glob(D+d+'/b??.npz')):
            o=D+'census/fb_'+d+f[-6:-4]+'.npy'
            if not os.path.exists(o):
                z=np.load(f); rec=z['rec'];mc=z['mc'];inf=z['inf']; i=mc[:,0].astype(int); s,b=mc[:,3],np.maximum(mc[:,4],1e-7); v=2*mc[:,2]*E.AU**3/86400**2/(b*E.AU)/np.maximum(s,1e-30)*1e3; e=Q.rel(b*E.AU/v/(np.where(inf[i,0]==2,2.,8.)*86400)); np.save(o,np.unique(rec[i[e*s>5e-6],1].astype(int)))
            out|=set(np.load(o).tolist())
    return out
def load():
    c=pd.concat([pd.DataFrame(np.load(f)['x'],columns=np.load(f)['cols']).assign(bin=int(f[-6:-4])) for f in sorted(glob.glob(D+'census/c??.npz'))],ignore_index=True); c['num']=c.num.astype(int)
    c['good']=(c.nG>=12)&(c.ngp>=25)&(c.ngdrop<.2*(c.ngdrop+c.ngp))&(c.f<3)&~c.num.isin(flybad()); c['mb']=(c.a>1.8)&(c.a<4.2)&(c.a*(1-c.e)>1.6)
    g=c.good&c.mb; K={}
    for k in ('A1','A2','A3'):
        z=c[k+'s']/c['e'+k+'s']; n=c['n_'+k]; K[k]=max(1.,mad(z[g])/mad(n[g])); c['z'+k]=z/K[k]
    return c,g,K
if __name__=='__main__':
    c,g,K=load(); print('asteroids',len(c),'good main belt',g.sum(),'scale',{k:round(v,3) for k,v in K.items()}); 
    for k in K: print(k,'max |z|: real %.2f null %.2f'%(c['z'+k][g].abs().max(),c['n_'+k][g].abs().max()),'counts above 4,4.5,5,5.5,6,6.5: real',[(c['z'+k][g].abs()>q).sum() for q in (4,4.5,5,5.5,6,6.5)],'null',[(c['n_'+k][g].abs()>q).sum() for q in (4,4.5,5,5.5,6,6.5)])
    print('impulse S>20,25,30,38,52 real',[(c.k_S[g]>q).sum() for q in (20,25,30,38,52)],'null',[(c.n_S[g]>q).sum() for q in (20,25,30,38,52)]); print('RTN S>40,50,66,90 real',[(c.k3_S[g]>q).sum() for q in (40,50,66,90)],'null',[(c.n3_S[g]>q).sum() for q in (40,50,66,90)])
    cols=['num','bin','rep','H','a','e','f','nG','ngp','ngdrop','rchi2','zA1','zA2','zA3','A1s','eA1s','A2s','eA2s','A3s','eA3s','A2g','eA2g','k_t','k_S','k_T','k_eT','k3_S']; q=c[c.good]; m=(q.zA1.abs()>5)|(q.zA2.abs()>5)|(q.zA3.abs()>5)|(q.k_S>30)|(q.k3_S>60); print(q[m][cols].round(2).to_string())
