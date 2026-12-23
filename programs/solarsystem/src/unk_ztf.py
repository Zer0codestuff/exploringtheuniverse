"""Independent check of the linked objects: public ZTF images at the predicted places (never used in the fit). For every image: flux in a 3 pixel aperture at the predicted place, and at 24 places around it (null).
unk_ztf.py NAME [NMAX]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,io,os,time,requests,unk_link as L; from astropy.io import fits; from astropy.wcs import WCS; D=L.D; Q=L.Q; I=D+'ztf/'; os.makedirs(I,exist_ok=True); JD=2455197.5; TT=69.184/86400
S_=requests.Session()
def phase(al): a=np.radians(al); t=np.tan(a/2); return -2.5*np.log10(.85*np.exp(-3.33*t**.63)+.15*np.exp(-1.87*t**1.22))
def eph(s,t,st=None):
    o=np.array([Q.planets(x)[3] for x in t])
    if st: o=o+Q.topo([st]*len(t),t)
    c,J,r=L.predict(s,t,o); X=o+c*r[:,None]-np.array([Q.planets(x)[0] for x in t]); R=np.linalg.norm(X,axis=1); al=np.degrees(np.arccos(np.clip((X*c).sum(1)/R,-1,1))); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*L.AS; so=o-np.array([Q.planets(x)[0] for x in t]); el=np.degrees(np.arccos(np.clip(-(so*c).sum(1)/np.linalg.norm(so,axis=1),-1,1))); return np.degrees(np.arctan2(c[:,1],c[:,0]))%360,np.degrees(np.arcsin(c[:,2])),r,R,al,sg,el
def load(n): s=[x for x in json.load(open(D+'objects.json')) if x['id']==n][0]; s['y']=np.array(s['y']); s['C']=np.array(s['C']); return s
def Hmag(s):
    ids=[int(x) for x in s['grp'].split('+')[0].split(',')]; g=pd.read_parquet(D+'type5.parquet'); g=g[g.source_id.isin(ids)&g.g_mag.notna()]
    if len(g)==0: return json.load(open(D+'H.json'))[s['id']]['ground'] if os.path.exists(D+'H.json') else None
    r=eph(s,L.E.tcb2tdb(g.epoch.values[::9])); return float(np.median(g.g_mag.values[::9]-5*np.log10(r[2]*r[3])-phase(r[4])))
def get(u,**k):
    for a in range(4):
        try:
            r=S_.get(u,timeout=60,**k)
            if r.status_code==200: return r
            if r.status_code==404: return None
        except requests.RequestException: pass
        time.sleep(3*(a+1))
def run(n,nmax=60):
    s=load(n); H=Hmag(s); t=np.arange(3000,6190,1.)+.35; ra,de,r,R,al,sg,el=eph(s,t); 
    if H is None: H=np.median([m-5*np.log10(1) for m in [18.5]])
    G=H+5*np.log10(r*R)+phase(al); ok=(de>-26)&(el>100)&(sg<4); print(n,'H(G) %.2f'%H,'days in reach',ok.sum(),'brightest G',np.round(np.sort(G[ok])[:3],2),'error arcsec',np.round(sg[ok].max() if ok.any() else 0,2)); k=np.flatnonzero(ok); k=k[np.argsort(G[k])][:400]; out=[]; 
    for i in k:
        if len(out)>=nmax or G[i]>20.9: break
        f=I+f'{n}_{t[i]:.0f}.csv'
        if not os.path.exists(f):
            q=get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',params=dict(POS=f'{ra[i]:.5f},{de[i]:.5f}',WHERE=f'obsjd>{JD+t[i]-.5} AND obsjd<{JD+t[i]+.5}',ct='csv')); open(f,'w').write(q.text if q else '')
        try: m=pd.read_csv(f)
        except Exception: continue
        for _,x in m.iterrows():
            if x.infobits>=2**25: continue
            tm=x.obsjd+(x.exptime/2)/86400-JD+TT; p=eph(s,np.array([tm]),'I41'); a,d=p[0][0],p[1][0]; fd=f'{int(x.filefracday):014d}'; nm=f'ztf_{fd}_{int(x.field):06d}_{x.filtercode}_c{int(x.ccdid):02d}_o_q{int(x.qid)}_sciimg.fits'; g=I+f'{n}_{nm}'
            if not os.path.exists(g):
                z=get(f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fd[:4]}/{fd[4:8]}/{fd[8:]}/{nm}',params=dict(center=f'{a:.6f},{d:.6f}',size='70arcsec',gzip='false'))
                if z is None: continue
                open(g,'wb').write(z.content)
            try: h=fits.open(g)[0]
            except Exception: continue
            im=h.data.astype(float); w=WCS(h.header); X,Y=w.all_world2pix([[a,d]],0)[0]; yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]
            if not(6<X<im.shape[1]-7 and 6<Y<im.shape[0]-7) : continue
            bg=np.nanmedian(im); sd=1.4826*np.nanmedian(np.abs(im-bg)); ap=lambda X,Y:np.nansum(np.where((xx-X)**2+(yy-Y)**2<=2.6**2,im-bg,0.)); F=ap(X,Y); an=[ap(X+9*np.cos(b)*c,Y+9*np.sin(b)*c) for c in (1.,1.6) for b in np.arange(12)*np.pi/6]; zp=h.header['MAGZP']; e=1.4826*np.median(np.abs(np.array(an)-np.median(an))); e=max(e,sd*np.sqrt(21.2)); out.append(dict(name=n,t=tm,filt=x.filtercode,ra=a,dec=d,sig=p[5][0],G=H+5*np.log10(p[2][0]*p[3][0])+phase(p[4][0]),F=F,e=e,snr=(F-np.median(an))/e,mag=zp-2.5*np.log10(F) if F>0 else np.nan,lim=zp-2.5*np.log10(5*e),file=os.path.basename(g),X=X,Y=Y,null=max(((v-np.median(an))/e for v in an))))
    o=pd.DataFrame(out); o.to_csv(D+f'ztf_{n}.csv',index=False)
    if len(o): print(o[['t','filt','G','sig','snr','null','mag','lim']].round(2).to_string(index=False)); print('images',len(o),'SNR>5',(o.snr>5).sum(),'median SNR %.1f'%o.snr.median())
def table():
    R=[]
    for n in 'ABCDEFG':
        s=load(n); H=Hmag(s); t=np.arange(3000,6190,1.)+.35; ra,de,r,R_,al,sg,el=eph(s,t); H=H if H is not None else np.nan; G=H+5*np.log10(r*R_)+phase(al); k=np.flatnonzero((de>-26)&(el>100)&(sg<4)&~(G>20.9)); k=k[np.argsort(G[k])][:120]; k.sort(); R.append(pd.DataFrame(dict(name=n,H=H,mjd=t[k]+55197-TT,ra=ra[k],dec=de[k],sigma=sg[k],G=G[k],elong=el[k])))
    o=pd.concat(R); o.round(5).to_csv(D+'ztf_predictions.csv',index=False); print(o.groupby('name').agg(n=('mjd','size'),H=('H','first'),bright=('G','min'),sig=('sigma','max')).round(2).to_string())
if __name__=='__main__' and sys.argv[1]=='table': table(); sys.exit()
if __name__=='__main__': run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 60)
