"""Tables of the node: orbits, observations with their source, places for 2027 with errors."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,unk_ztf as Z,unk_elemchk as EC; D=L.D; Q=L.Q; N=sys.argv[1] if len(sys.argv)>1 else D+'node_'
H=json.load(open(D+'H.json')); Hd=lambda n:H[n]['gaia'] if H[n]['gaia'] is not None else H[n]['ground']; R=[]; EP=[]; OB=[]; T=L.table()
from datetime import datetime,timedelta
day=lambda t:(datetime(2010,1,1)+timedelta(days=float(t))).strftime('%Y-%m-%d')
for x in json.load(open(D+'objects.json')):
    n=x['id']; s=dict(y=np.array(x['y']),t0=x['t0'],C=np.array(x['C'])); X=Q.prop(s['t0'],s['y'][None],np.zeros((1,3)),np.array([6003.]))[0,0]; P=Q.planets(6003.)[0]; V=Q.planets(6003.5)[0]-Q.planets(6002.5)[0]; el=EC.ang(X[:3]-P,X[3:6]-V); el=dict(zip(('a','e','i','node','peri'),el[:5])) if not isinstance(el,dict) else el
    t=np.arange(6209.,6574.,1.); e=Z.eph(s,t); ra,de,r,Rr,al,sg,elo=e[:7]; h=Hd(n); G=h+5*np.log10(r*Rr)+Z.phase(al); k=int(np.argmin(np.where(elo>90,G,99))); trk=x['grp'].split('+')[1:]; st=sorted({z.split(':')[1] for z in trk}); mags=H[n]['all']
    xs=L.elems(s,1500); R.append(dict(body=n,gaia=x['grp'].split('+')[0],a=el['a'],e=el['e'],i=el['i'],node=el['node'],peri=el['peri'],q=el['a']*(1-el['e']),Q=el['a']*(1+el['e']),sig_a=xs.a.std(),H_gaia=H[n]['gaia'],H_ground=H[n]['ground'],tracklets=len(trk),sites=' '.join(st),arc_yr=x['arc']/365.25,chi2=x['chi2'],dof=x['dof'],best_2027=day(t[k]),V_2027=G[k]+.2,ra=ra[k],dec=de[k],err_arcsec=sg[k]))
    for j in range(0,365,10): EP.append(dict(body=n,date=day(t[j]),ra=round(ra[j],5),dec=round(de[j],5),V=round(G[j]+.2,2),elong=round(elo[j],1),err_arcsec=round(sg[j],2)))
R=pd.DataFrame(R); R.to_csv(N+'orbits.csv',index=False); pd.DataFrame(EP).to_csv(N+'ephemeris_2027.csv',index=False); print(R.drop(columns=['chi2','dof','node','peri']).round(3).to_string())
