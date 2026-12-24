"""Is -4161390590 the lost asteroid 2002 PB161? Joint orbit of Gaia, TESS and DECam (2019) with the MPC observations of August 2002. unk_pb161.py ID DESIGNATION"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,requests,erfa,unk_link as L,unk_grow2 as GR,unk_imggrow as IG; D='data/solarsystem/unk/'; AS=L.AS
sid,des=int(sys.argv[1]),sys.argv[2]; f=D+f"mpc_{des.replace(' ','_')}.json"
if not os.path.exists(f): r=requests.get('https://data.minorplanetcenter.net/api/get-obs',json=dict(desigs=[des],output_format=['OBS_DF']),timeout=120); r.raise_for_status(); open(f,'w').write(r.text)
o=[]
for r in json.load(open(f))[0]['OBS_DF']:
    for l in str(r['obs80']).split('\n'):
        if len(l)<80: continue
        d=float(l[23:32]); mj=erfa.cal2jd(int(l[15:19]),int(l[20:22]),int(d))[1]+d%1; o.append((mj-55197+69.184/86400-(5 if mj<56109 else 0)/86400,15*(float(l[32:34])+float(l[35:37])/60+float(l[38:44])/3600),(float(l[45:47])+float(l[48:50])/60+float(l[51:56])/3600)*(-1 if l[44]=='-' else 1),l[77:80],l[65:71].strip()))
o=pd.DataFrame(o,columns=['t','ra','dec','st','mag']).sort_values('t'); print(o.to_string())
S,j=IG.base(sid); f=D+f'decam/imggrow_{-sid}.csv'
if os.path.exists(f):
    for m in pd.read_csv(f).itertuples():
        if m.ok: GR.put(S,pd.Series(dict(t=m.t,exposure=m.key)),pd.Series(dict(ra=m.ra,dec=m.dec)),.1)
j=json.load(open(D+f'grow3_{-sid}.json')); s=L.solve(S,np.array(j['y']),j['t0']); print('before',L.show(s)); t=o.t.values; ob=np.array([L.Q.planets(x)[3] for x in t])+L.Q.topo(o.st.tolist(),t); c,J,r=L.predict(s,t,ob); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*AS; u=L.uv(o.ra.values,o.dec.values); a,d=np.radians(o.ra.values),np.radians(o.dec.values); e1,e2=np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]
print('predicted for 2002 without these data: off arcsec',np.round(((u-c)*e1).sum(1)*AS)[:3],np.round(((u-c)*e2).sum(1)*AS)[:3],'one sigma',np.round(sg[:3]))
S.add(t,ob,u,e1,e2,np.full(len(t),.7),np.full(len(t),.7),['M'+x for x in o.st]); z=L.solve(S,s['y'],s['t0'],it=30); print('joint',L.show(z),'chi2 rise %.1f for %d numbers'%(z['chi2']-s['chi2'],2*len(t))); n=len(z['t']); m=np.array([str(x)[0]=='M' for x in z['lab']]); print('rms of 2002 residuals arcsec %.2f'%(.7*np.sqrt(np.mean(np.r_[z['res'][:n][m],z['res'][n:][m]]**2)))); json.dump(dict(id=sid,des=des,y=z['y'].tolist(),t0=z['t0'],C=z['C'].tolist(),chi2=z['chi2'],dof=z['dof'],H=j['H'],labels=[str(x) for x in z['lab']]),open(D+f'joined_{-sid}.json','w'))
