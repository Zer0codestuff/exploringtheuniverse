"""ZTF images at the predicted places of the near-Earth body (26 April to 16 May 2019). unk_neoztf.py ORBIT.json list | get SIZE_ARCSEC"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,io,os,json,unk_link as L,unk_neopred as P,unk_ztf as Z; D='data/solarsystem/unk/neo/'; Q=L.Q; JD=2455197.5; TT=69.184/86400; os.makedirs(D+'ztf',exist_ok=True)
def place(s,t,H=22.86,st='I41'):
    o=np.array([Q.planets(x)[3] for x in t])+Q.topo([st]*len(t),t); c,J,r=L.predict(s,t,o); X=o+c*r[:,None]-np.array([Q.planets(x)[0] for x in t]); R=np.linalg.norm(X,axis=1); al=np.arccos(np.clip((X*c).sum(1)/R,-1,1)); a=np.arctan2(c[:,1],c[:,0]); d=np.arcsin(c[:,2]); e1=np.c_[-np.sin(a),np.cos(a),0*a]; e2=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; B=np.stack([np.einsum('njk,nk->nj',J,e1),np.einsum('njk,nk->nj',J,e2)],2)*L.AS; C=np.einsum('nja,jl,nlb->nab',B,s['C'],B); return np.degrees(a)%360,np.degrees(d),C,H+5*np.log10(r*R)+P.ph(al)
if __name__=='__main__':
    s=P.load(sys.argv[1]); tb=s['t0']; out=[]
    for day in np.arange(3401.35,3425,1.):
        t=np.array([day]); a,d,C,V=place(s,t); sg=np.sqrt(np.linalg.eigvalsh(C[0])[1])
        for h in (-.18,-.1,0.,.1):                 # it moves degrees per day: ask at several moments of the night
            a,d,C,V=place(s,t+h); f=D+f'ztf/q_{day:.0f}_{h:.2f}.csv'
            if not os.path.exists(f): q=Z.get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',params=dict(POS=f'{a[0]:.5f},{d[0]:.5f}',SIZE='1.0',WHERE=f'obsjd>{JD+day+h-.055-TT} AND obsjd<{JD+day+h+.055-TT}',ct='csv')); open(f,'w').write(q.text if q else '')
            try: m=pd.read_csv(f)
            except Exception: continue
            for _,x in m.iterrows():
                tm=x.obsjd+x.exptime/2/86400-JD+TT; p=place(s,np.array([tm])); da=(p[0][0]-np.array([x.ra1,x.ra2,x.ra3,x.ra4]))*np.cos(np.radians(p[1][0])); dd=p[1][0]-np.array([x.dec1,x.dec2,x.dec3,x.dec4]); ins=(da.min()<0<da.max()) and (dd.min()<0<dd.max()); w,E=np.linalg.eigh(p[2][0]); q2=place(s,np.array([tm+.01])); out.append(dict(jd=x.obsjd,exp=x.exptime,filt=x.filtercode,ra=p[0][0],dec=p[1][0],V=p[3][0],smaj=np.sqrt(w[1]),smin=np.sqrt(w[0]),pa=np.degrees(np.arctan2(E[0,1],E[1,1])),rate=np.hypot((q2[0][0]-p[0][0])*np.cos(np.radians(p[1][0])),q2[1][0]-p[1][0])*3600/.24,inside=ins,maglim=x.maglimit,fd=int(x.filefracday),field=int(x.field),ccd=int(x.ccdid),qid=int(x.qid),info=x.infobits))
    o=pd.DataFrame(out).drop_duplicates(['fd','field','ccd','qid']); o=o[o.inside]; o.to_csv(D+'ztf_list.csv',index=False); print(len(o)); print(o[['jd','exp','filt','ra','dec','V','smaj','smin','pa','rate','maglim','field','ccd','qid']].round(3).to_string())
