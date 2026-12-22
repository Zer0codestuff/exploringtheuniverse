"""Census of one joint bin: census.py BIN -> data/solarsystem/census/cXX.npz with columns COLS.
For every asteroid: A1, A2, A3 (alone and together), strongest impulse; the same impulse scan on a null (signs of whole Gaia visits and of whole
station seasons flipped at random) and on data with one injected impulse."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, time, os
COLS=['num','H','a','e','inc','f','nG','ngp','ngdrop','ntdrop','rchi2','A1s','eA1s','A2s','eA2s','A3s','eA3s','A1','eA1','A2','eA2','A3','eA3','A2g','eA2g','hh','nm','cond',
 'k_t','k_S','k_T','k_eT','k_S3','k_R3','k_T3','k_N3','k3_t','k3_S','smin','s_med','smed_gaia',
 'n_S','n_eT','n3_S','n_A2','n_A3','n_A1','i_t','i_dv','i_eT','i_S','i_t2','i_T','iA2','iA2r','iA2e','rep']
TK=np.arange(-4600,5900,50.); SMAX=150.
def best(k,s2):
    k=k[(k[:,3]>0)&(k[:,3]<SMAX)]
    if not len(k): return None,None,k
    return k[np.argmax(k[:,1])],k[np.argmax(k[:,4])],k
def ngr(p):
    out=[]
    for j in range(3): c,e,r,_=p.solve(p.Ang[:,j:j+1]); out+=[c[-1],e[-1]]
    c,e,r,_=p.solve(p.Ang); return out+[c[-3],e[-3],c[-2],e[-2],c[-1],e[-1]]
def rc(p,extra=None):
    c,e,r,_=p.solve(extra); return (r**2).sum()/max(1,len(r)-len(c)),c
def flip(p,c,rng):
    """sign flip whole Gaia visits (gap 2 d) and whole station seasons, on the residuals of the ballistic fit"""
    w=p.raw(c); nG=p.nG; g=np.r_[0,np.cumsum(np.diff(p.t[:nG])>2)] if nG else np.zeros(0,int); s=np.ones(len(w)); s[:nG]=rng.choice([-1,1],(g.max()+1 if nG else 1))[g]
    if p.ng: s[nG:]=rng.choice([-1,1],p.ng)[p.grp[nG:]]
    return p.A@c+w*s
def one(d,rng,inj=True):
    p=J.fit(d); r2,c=rc(p); r=d['rec']; x,v=J.helio(d); h=np.cross(x,v); inc=np.degrees(np.arccos((h@np.array([0,-0.3977772,0.9174821]))/np.linalg.norm(h)))
    o=dict(num=d['num'],H=d['H'],a=r[4],e=r[5],inc=inc,f=p.f,nG=p.nG,ngp=p.ngp,ngdrop=p.ngdrop,ntdrop=p.ntdrop,rchi2=r2,nm=p.nm)
    o.update(zip(['A1s','eA1s','A2s','eA2s','A3s','eA3s','A1','eA1','A2','eA2','A3','eA3'],ngr(p)))
    q=J.Prob(d,ground=False,trkeep=p.tk); q.scale_gaia(p.f); cg,eg,_,_=q.solve(q.Ang[:,1:2]); o['A2g'],o['eA2g']=cg[-1],eg[-1]
    k=J.scan(p,TK); a,b,kk=best(k,r2); o['s_med']=np.median(k[k[:,3]>0,3]) if (k[:,3]>0).any() else np.nan; 
    if a is None: return o
    tk=kk[:,0]; o['cond']=len(kk); u=(kk[:,0]>1680)&(kk[:,0]<3670); o['smed_gaia']=np.median(kk[u,3]) if u.any() else np.nan; o['smin']=kk[:,3].min()
    o.update(k_t=a[0],k_S=a[1],k_T=a[2],k_eT=a[3],k_S3=a[4],k_R3=a[5],k_T3=a[6],k_N3=a[7],k3_t=b[0],k3_S=b[4])
    y0=p.y.copy(); p.y=flip(p,c,rng); k=J.scan(p,tk); i=np.argmax(k[:,1]); o['n_S']=k[i,1]; o['n_eT']=k[i,3]; o['n3_S']=k[:,4].max(); w=ngr(p); o['n_A1'],o['n_A2'],o['n_A3']=w[0]/w[1],w[2]/w[3],w[4]/w[5]; p.y=y0
    if inj:
        # impulse in a random direction on the sphere, transverse part recorded; through the complete chain with clipping
        i=rng.integers(len(kk)); t0=kk[i,0]+rng.uniform(-25,25); A=kk[i,3]*rng.uniform(3,20)*rng.choice([-1,1]); D=J.kick.kickmat(x,v,t0-p.tg); dd=dict(d); st=lambda t:(t>t0)
        dd['R']=d['R']+st(d['geo'][:,0])*(d['P'][:,:6]@D)[:,1]*A; H=d['h'].copy(); g=st(H[:,0]); s=np.einsum('ijk,k->ij',d['gP'][:,:,:6],D[:,1])*A; H[:,4]+=g*s[:,0]; H[:,5]+=g*s[:,1]; dd['h']=H
        pi=J.fit(dd); k=J.scan(pi,tk); j=np.argmax(k[:,1]); o.update(i_t=t0,i_dv=A,i_eT=kk[i,3],i_S=k[j,1],i_t2=k[j,0],i_T=k[j,2])
        A=o['eA2s']*rng.uniform(3,20)*rng.choice([-1,1]); dd=dict(d); dd['R']=d['R']+d['P'][:,7]*1e-13*A; H=d['h'].copy(); H[:,4]+=d['gP'][:,0,7]*1e-13*A; H[:,5]+=d['gP'][:,1,7]*1e-13*A; dd['h']=H; pi=J.fit(dd); c,e,_,_=pi.solve(pi.Ang[:,1:2]); o.update(iA2=A,iA2r=c[-1],iA2e=e[-1])
    return o
def main(b,src='data/solarsystem/joint/',dst='data/solarsystem/census/',nmax=None,rep=True):
    rng=np.random.default_rng(1000+b); rows=[]; t0=time.time()
    for part in ((0,1) if rep else (0,)):
        J.JD=src if part==0 else 'data/solarsystem/rep/'; B=J.Bin(b); med=np.array([np.median(np.abs(B.gh[B.ga[i]:B.ga[i+1],4:6]).max(1)) if B.ga[i+1]>B.ga[i]+5 else np.nan for i in range(len(B.rec))])
        sel=np.flatnonzero((np.diff(B.a)>=12)&(np.diff(B.ga)>=25)&(B.rec[:,1]>0)&(med<=3))
        for n,i in enumerate(sel[:nmax]):
            try: o=one(B.get(i),rng,inj=n%8==0 or nmax is not None)
            except Exception as ex: print('fail',B.rec[i,1],repr(ex)[:100],flush=True); continue
            o['rep']=part; rows.append([o.get(c,np.nan) for c in COLS])
            if n%1000==0: print(b,part,n,len(sel),round(time.time()-t0),flush=True)
    os.makedirs(dst,exist_ok=True); np.savez(f'{dst}c{b:02d}.npz',x=np.array(rows),cols=COLS); print('census',b,'done',len(rows),round(time.time()-t0),flush=True)
if __name__=='__main__':
    if len(sys.argv)>2: main(int(sys.argv[1]),'data/solarsystem/jt/','data/solarsystem/jtc/',int(sys.argv[2]),False)
    else: main(int(sys.argv[1]))
