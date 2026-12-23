"""Residuals of the MPC observations of a designated object against a linked orbit. unk_known.py LINKFILE ID DESIGNATION"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,response as Q,requests,os; D=L.D
def obs(des):
    f=D+'mpc_'+des.replace(' ','_').replace('/','_')+'.txt'
    if not os.path.exists(f):
        r=requests.get('https://data.minorplanetcenter.net/api/get-obs',json=dict(desigs=[des],output_format=['OBS80']),timeout=120); open(f,'w').write(r.json()[0].get('OBS80','') if r.ok else '')
    return Q.parse(open(f).read())[0]
if __name__=='__main__':
    s=[x for x in json.load(open(D+sys.argv[1])) if x['id']==int(sys.argv[2])][0]; s={**s,'y':np.array(s['y']),'C':np.array(s['C'])}
    for des in sys.argv[3:]:
        R=obs(des); t=np.array([r[0] for r in R]); o=np.array([Q.planets(x)[3] for x in t])+Q.topo([r[3] for r in R],t); c,J,r=L.predict(s,t,o); u=np.array([[np.cos(x[2])*np.cos(x[1]),np.cos(x[2])*np.sin(x[1]),np.sin(x[2])] for x in R]); print(des,len(R),'observations; distance from the orbit in arcsec: min %.1f median %.1f'%tuple(np.quantile(np.linalg.norm(u-c,axis=1)*L.AS,[0,.5])),'predicted error',np.round(np.median(np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J)))*L.AS,1),'years',2010+t.min()/365.25,2010+t.max()/365.25)
