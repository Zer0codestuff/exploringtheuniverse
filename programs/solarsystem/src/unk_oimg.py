"""DECam images at the places predicted by an orbit file (grow2_ID.json, or any json with y, t0, C, H). Prediction written first (decam/pred_img.csv). unk_oimg.py ID list|KEYS.. [MAXSIG]   list: only print the images whose field contains the body, with expected magnitude and error."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,time,unk_link as L,unk_ztf as Z,unk_decimg as I; from scipy.interpolate import CubicSpline as CS; D=I.D; AS=L.AS
def orb(sid): q=json.load(open(D+f'grow2_{-sid}.json')); return dict(y=np.array(q['y']),t0=q['t0'],C=np.array(q['C']),t=np.array([q['t0']]),H=q['H'])
def eph(s,t):
    t=np.atleast_1d(t).astype(float); pl=np.array([L.Q.planets(x)[[0,3]] for x in t]); o=pl[:,1]+L.Q.topo(['W84']*len(t),t); c,J,r=L.predict(s,t,o); h=c*r[:,None]+o-pl[:,0]; R=np.linalg.norm(h,axis=1); al=np.degrees(np.arccos(np.clip((c*h).sum(1)/R,-1,1))); ra=np.degrees(np.arctan2(c[:,1],c[:,0]))%360; de=np.degrees(np.arcsin(c[:,2])); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*AS; return ra,de,sg,s['H']+5*np.log10(r*R)+Z.phase(al)
def images(s,maxsig=60.,gmax=23.5):
    l=pd.read_parquet(D+'decam/list.parquet'); l=l[(l.instrument=='decam')&(l.exposure>=20)]; l['key']=l.archive_filename.str.split('/').str[-1].str[:17]; l=l.sort_values('archive_filename').drop_duplicates('key',keep='last'); tg=np.arange(l.t.min()-1,l.t.max()+2,1.); ra,de,sg,G=eph(s,tg); f=CS(tg,L.uv(ra,de)); u=f(l.t.values); u/=np.linalg.norm(u,axis=1)[:,None]; l=l.assign(sg=np.interp(l.t,tg,sg),G=np.interp(l.t,tg,G)); return l[((u*L.uv(l.ra_center.values,l.dec_center.values)).sum(1)>np.cos(np.radians(1.1)))&(l.sg<maxsig)&(l.G<gmax)].sort_values('sg')
if __name__=='__main__':
    sid=int(sys.argv[1]); s=orb(sid); l=images(s,float(sys.argv[-1]) if sys.argv[-1].replace('.','').isdigit() else 60.); print(sid,'images',len(l),'H %.2f'%s['H'])
    if sys.argv[2]=='list': print(l[['key','ifilter','exposure','t','G','sg']].assign(ifilter=l.ifilter.str[:2]).round(2).head(60).to_string(index=False)); sys.exit()
    ks=[k for k in sys.argv[2:] if '_' in k]; l=l[l.key.str.contains('|'.join(ks))]
    for x in l.itertuples():
        e=eph(s,[x.t,x.t+.01]); ra,de=e[0][0],e[1][0]; mv=np.array([(e[0][1]-e[0][0])*np.cos(np.radians(de)),e[1][1]-e[1][0]])*3600/864*x.exposure; open(D+'decam/pred_img.csv','a').write(','.join(map(str,(sid,x.key,time.strftime('%F %T'),round(x.t,6),round(ra,6),round(de,6),round(e[3][0],2),round(e[2][0],2))))+'\n')
        q,msg=I.fetch(x.md5sum,x.ra_center,x.dec_center,ra,de)
        if q is None: print(x.key,x.ifilter[:2],'G %.2f'%e[3][0],msg,flush=True); continue
        m=I.measure(q,ra,de,mv,2010+x.t/365.25)
        if m is None: print(x.key,'edge'); continue
        print(x.key,x.ifilter[:2],'pred G %.2f sig %.2f | S/N %.1f (null 95%% %.1f max %.1f of %d) offset E %.2f N %.2f arcsec G* %.2f fwhm %.2f stars %d | nearest star %.1f arcsec g %.1f'%(e[3][0],e[2][0],m['sn'],m['null95'],m['nullmax'],m['nnull'],m['dE'],m['dN'],m['G'],m['fwhm'],m['nstar'],m['star_arcsec'],m['star_g']),flush=True); pd.DataFrame([dict(name=sid,key=x.key,filt=x.ifilter[:2],t=x.t,predG=e[3][0],sig=e[2][0],pra=ra,pdec=de,**m)]).to_csv(D+'decam/img_meas.csv',mode='a',header=False,index=False)
