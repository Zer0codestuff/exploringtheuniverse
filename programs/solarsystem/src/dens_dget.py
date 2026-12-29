"""Single published diameters (every method and survey) of all belt bodies of D >= 40 km from the SsODNet data cloud (IMCCE). -> data/solarsystem/dens/diam.json"""
import json,os,time,urllib.request,urllib.parse,pandas as pd; from concurrent.futures import ThreadPoolExecutor
F='data/solarsystem/dens/diam.json'; p=pd.read_parquet('data/solarsystem/cat/phys.parquet'); p=p[(p.D>=40)&p.a.between(2,3.75)]; C=json.load(open(F)) if os.path.exists(F) else {}
def f(r):
    u='https://ssp.imcce.fr/webservices/ssodnet/api/datacloud.php?'+urllib.parse.urlencode({'-name':r[1],'-resource':'Diamalbedo','-mime':'json'})
    for k in range(4):
        try: d=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=60)); break
        except Exception: time.sleep(4); d=None
    if not d or not d.get('flag'): return r[0],None
    return r[0],[{k:x.get(k) for k in ('num','diameter','err_diameter_up','err_diameter_down','method','shortbib','year','selection')} for z in d['data'] for x in z['datacloud'].get('diamalbedo',[])]
todo=[(str(int(n)),a) for n,a in zip(p.number,p.name) if str(int(n)) not in C]; t0=time.time()
with ThreadPoolExecutor(3) as e:
    for i,(n,x) in enumerate(e.map(f,todo)):
        if x is not None: C[n]=x
        if i%50==0: json.dump(C,open(F+'.tmp','w')); os.replace(F+'.tmp',F); print(i,len(C),round(time.time()-t0),flush=True)
json.dump(C,open(F+'.tmp','w')); os.replace(F+'.tmp',F); print('done',len(C),'of',len(p))
