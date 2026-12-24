"""Orbit growth through DECam images: always the image with the smallest predicted error next. Prediction written to decam/pred_img.csv before the image is opened, search inside 4 sigma (at least 1.6 arcsec), the body fitted together with the Gaia stars.
Accepted: S/N above 7, magnitude within .7 of the prediction, inside the error ellipse, joint chi2 +9 at most, and a chance below 2% for a field source of that brightness (or up to .7 mag fainter) at this distance or closer, from 120 random places of the same CCD searched in the same way. unk_imggrow.py ID [MAXSIG]
Every image is counted, misses too -> decam/imggrow_ID.csv; orbit back to grow2_ID.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,time,unk_link as L,unk_oimg as O,unk_decimg as I,unk_grow2 as GR; D=O.D
def base(sid):
    j=json.load(open(D+f'grow2_{-sid}.json')); lab=j['labels']; S=L.Set().gaia([sid])
    if any(x[0]=='T' for x in lab): S,s=GR.seed(sid,'tess')
    elif any(x[0]=='N' for x in lab): S,s=GR.seed(sid,'nsc')
    return S,j
def run(sid,maxsig=6.,sh=0.):
    S,j=base(sid); g3=D+f'grow3_{-sid}.json'; j=json.load(open(g3)) if os.path.exists(g3) and '-redo' not in sys.argv else j; s=L.solve(S,np.array(j['y']),j['t0'],it=20); s['H']=j['H']; R=[]; done=set(str(x)[1:18] for z in S.lab for x in z if str(x)[0]=='N'); f=D+f'decam/imggrow_{-sid}.csv'
    if os.path.exists(f) and '-redo' not in sys.argv:
        for m in pd.read_csv(f).itertuples():
            done.add(m.key); R.append({k:getattr(m,k) for k in m._fields[1:]})
            if m.ok: GR.put(S,pd.Series(dict(t=m.t,exposure=m.key)),pd.Series(dict(ra=m.ra,dec=m.dec)),.1)
        s=L.solve(S,s['y'],s['t0'],it=20); s['H']=j['H']
    print(sid,L.show(s),flush=True)
    while True:
        l=O.images(s,maxsig); l=l[~l.key.isin(done)]
        if not len(l): break
        x=l.iloc[0]; done.add(x.key); e=O.eph(s,[x.t,x.t+.01]); ra,de,sg,G=(e[k][0] for k in range(4)); mv=np.array([(e[0][1]-ra)*np.cos(np.radians(de)),e[1][1]-de])*3600/864*x.exposure
        open(D+'decam/pred_img.csv','a').write(','.join(map(str,(sid,x.key,time.strftime('%F %T'),round(x.t,6),round(ra,6),round(de,6),round(G,2),round(sg,2))))+'\n'); r=dict(key=x.key,filt=x.ifilter[:2],t=x.t,G=G,sig=sg,ok=False,msg='',ra=np.nan,dec=np.nan,sn=np.nan,Gm=np.nan,dE=np.nan,dN=np.nan,chance=np.nan,dchi2=np.nan)
        try: q,msg=I.fetch(x.md5sum,x.ra_center,x.dec_center,ra,de)
        except Exception as ex: q,msg=None,type(ex).__name__
        if q is None: r['msg']=msg
        else:
            m=I.measure(q,ra,de,mv,2010+x.t/365.25,reach=float(np.clip(np.ceil(4*sg/.263),6,60)))
            if m is None: r['msg']='edge'
            else:
                re_=float(np.clip(np.ceil(4*sg/.263),6,60))*.263; ch=np.mean((np.array(m['nullG'])<m['G']+.7)); ch=1-(1-min(ch,.99))**(np.pi/4*(max(np.hypot(m['dE'],m['dN']),.4)/re_)**2); r.update(ra=m['ra'],dec=m['dec'],sn=m['sn'],Gm=m['G'],dE=m['dE'],dN=m['dN'],chance=ch,msg='fwhm %.1f star %.1f g %.1f'%(m['fwhm'],m['star_arcsec'],m['star_g']))
                if m['sn']>7 and abs(m['G']-G)<.7+.3*(x.ifilter[:1] in 'gzYu') and ch<=.02:
                    GR.put(S,pd.Series(dict(t=x.t,exposure=x.key)),pd.Series(dict(ra=m['ra'],dec=m['dec'])),.1); z=L.solve(S,s['y'],s['t0'],it=20); r['dchi2']=z['chi2']-s['chi2']
                    if r['dchi2']<9: z['H']=s['H']; s=z; r['ok']=True
                    else: [getattr(S,a).pop() for a in ('t','o','u','p','q','sp','sq','lab')]
        R.append(r); print('  ',r['key'],r['filt'],'dt %.0f d G %.2f sig %.2f |'%(x.t-s['t0'],G,sg),'S/N %.1f G* %.2f off %.2f %.2f chance %.3f dchi2 %.1f'%tuple(r[k] for k in ('sn','Gm','dE','dN','chance','dchi2')),r['msg'],'ACCEPTED '+L.show(s) if r['ok'] else '',flush=True); pd.DataFrame(R).to_csv(f,index=False)
    used={sid}; H=s['H']; s,acc=L.grow([sid],shift=sh,verb=False,maxsig=900.,init=(S,s,used,[])); s['H']=H; print('MPC tracklets accepted',[(a[0],a[1],'%.0f d'%(a[2]-s['t0']),'sig %.0f'%a[5],'x2 %.1f'%a[7]) for a in acc],L.show(s),flush=True)
    lab=np.concatenate(S.lab); json.dump(dict(id=sid,y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof'],H=s['H'],labels=[str(x) for x in lab],mpc=[list(map(str,a)) for a in acc],images=int(sum(r['ok'] for r in R))),open(D+f'grow3_{-sid}.json','w')); print('images',len(R),'accepted',sum(r['ok'] for r in R),L.show(s)); return s
if __name__=='__main__': run(int(sys.argv[1]),float(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2][0]!='-' else 6.)
