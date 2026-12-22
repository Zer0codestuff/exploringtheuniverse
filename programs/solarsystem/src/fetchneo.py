"""Public data for the consequences: MPC observations (API) and JPL state vectors (Horizons) of the JPL risk list, recent and coming close approachers, asteroids with a JPL A2 value, and 3I/ATLAS. One request at a time."""
import requests,json,os,time,re,sys
D='data/solarsystem/pm/'
def get(url,**k):
    for a in range(5):
        try:
            r=requests.get(url,timeout=120,**k)
            if r.status_code==200: return r
            if r.status_code in (400,404): return None
        except requests.RequestException: pass
        time.sleep(10*(a+1))
def fn(des): return re.sub(r'[^A-Za-z0-9]','_',des)
def obs(des):
    f=D+'mpc/'+fn(des)+'.txt'
    if not os.path.exists(f):
        r=get('https://data.minorplanetcenter.net/api/get-obs',json=dict(desigs=[des],output_format=['OBS80'])); time.sleep(.3)
        if r is None: return None
        try: t=r.json()[0]['OBS80'] or ''
        except Exception: t=''
        open(f,'w').write(t)
    return open(f).read()
def lists():
    s=get('https://ssd-api.jpl.nasa.gov/sentry.api').json()['data']; json.dump(s,open(D+'sentry.json','w')); c=get('https://ssd-api.jpl.nasa.gov/cad.api',params={'date-min':'2025-01-01','date-max':'2040-01-01','dist-max':'0.05','h-max':'23'}).json(); json.dump(c,open(D+'cad.json','w'))
    a=json.load(open('data/solarsystem/cat/jplA2.json')); S=[x['des'] for x in s if x['last_obs']>='2019']; C=[x[0] for x in c['data']]; A=[x[0] for x in a['data'] if dict(zip(a['fields'],x)).get('A2')]; return S,C,A
if __name__=='__main__':
    S,C,A=lists(); L=list(dict.fromkeys(['3I']+A+C+S)); print(len(S),len(C),len(A),len(L),flush=True)
    for i,d in enumerate(L):
        t=obs(d)
        if i%100==0: print(i,d,None if t is None else len(t)//81,flush=True)
    print('done')
