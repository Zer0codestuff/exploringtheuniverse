"""Known asteroids of V < 20 near the track in the TESS images (JPL Small-Body Identification, observer TESS, every 6 hours). unk_neotrack.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,time,unk_tess2 as T2,unk_neopred as P; D=T2.D; s=P.load(sys.argv[1]); tb=s['t0']; tp=T2.tess(); JD=2455197.5; out=[]; n=0
def sx(v,k): v=abs(v); a=int(v); b=int((v-a)*60); return f'{a:02d}-{b:02d}-{((v-a)*60-b)*60:05.2f}'
for d in np.r_[-3.,-2.,-1.,0.,1.,1.7,4.2,5.,9.,9.7,10.4,11.,11.6,12.2]:
    t=np.array([tb+d]); a,e=T2.path(s['y'],tb,tp,t); q={'mpc-code':'500','obs-time':f'{t[0]+JD-69.184/86400:.5f}','fov-ra-center':sx(a[0]/15,1),'fov-dec-center':'M'+sx(e[0],1),'fov-ra-hwidth':'0.25','fov-dec-hwidth':'0.25','two-pass':'true','suppress-first-pass':'true','mag-required':'true','vmag-lim':'20'}
    try: r=requests.get('https://ssd-api.jpl.nasa.gov/sb_ident.api',params=q,timeout=200).json()
    except Exception as x: print(d,'failed',str(x)[:80]); continue
    n+=1; print(d,len(r.get('data_second_pass',[])),flush=True)
    for w in r.get('data_second_pass',[]): w=dict(zip(r['fields_second'],w)); out.append((round(d,2),w['Object name'],w['Visual magnitude (V)'],w.get("Dist. from center Norm (\")"))); 
    if n==1: print({k:v for k,v in r.items() if k not in('data_second_pass',)})
print(n,'moments asked;',len(out),'known asteroids of V < 20 within 0.25 deg'); print(pd.DataFrame(out,columns=['day','name','V','dist']).to_string())
