"""Does a grown orbit pass through the published observations of a named object? unk_desig.py ORBIT.json 'DESIGNATION'.. : predicted minus observed place at the first and last observation, with the orbit's own error."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,requests,erfa,unk_link as L; D=L.D; Q=L.Q; AS=L.AS
def obs(des):
    f=D+f"mpc_{des.replace(' ','_')}.json"; o=[]
    if not os.path.exists(f): r=requests.get('https://data.minorplanetcenter.net/api/get-obs',json=dict(desigs=[des],output_format=['OBS_DF']),timeout=120); r.raise_for_status(); open(f,'w').write(r.text)
    for r in json.load(open(f))[0]['OBS_DF']:
        for l in str(r['obs80']).split('\n'):
            if len(l)<80 or l[14] in 'sS': continue
            d=float(l[23:32]); mj=erfa.cal2jd(int(l[15:19]),int(l[20:22]),int(d))[1]+d%1; o.append((mj-55197+(69.184 if mj>57753 else 68.184 if mj>57203 else 67.184 if mj>56108 else 66.184)/86400,15*(float(l[32:34])+float(l[35:37])/60+float(l[38:44])/3600),(float(l[45:47])+float(l[48:50])/60+float(l[51:56])/3600)*(-1 if l[44]=='-' else 1),l[77:80]))
    return sorted(o)
if __name__=='__main__':
    q=json.load(open(sys.argv[1])); s=dict(y=np.array(q['y']),t0=q['t0'],C=np.array(q['C']))
    for des in sys.argv[2:]:
        o=obs(des); o=[o[0],o[-1]]; t=np.array([x[0] for x in o]); g=np.array([Q.planets(x)[3] for x in t]); c,J,r=L.predict(s,t,g); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*AS; u=L.uv(np.array([x[1] for x in o]),np.array([x[2] for x in o])); print(sys.argv[1].split('/')[-1],des,'arc %.0f d'%(t[1]-t[0]),'off (deg)',np.round(np.degrees(np.linalg.norm(u-c,axis=1)),3),'own error (arcsec)',np.round(sg,1))
