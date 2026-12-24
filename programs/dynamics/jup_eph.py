"""Goal J: position of Jupiter, Saturn and Gaia from JPL Horizons (barycentric, ICRF, geometric states, TDB, every 6 h), 2014-07-20 to 2020-01-25"""
import requests,re,numpy as np,pandas as pd,os
os.makedirs('data/dynamics/jup',exist_ok=True)
for n,c in(('gaia','-139479'),('jupiter','599'),('saturn','699')):
    o=[]
    for a,b in(('2014-07-20','2017-01-01'),('2017-01-01','2020-01-26')):
        r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'{c}'",OBJ_DATA="'NO'",MAKE_EPHEM="'YES'",EPHEM_TYPE="'VECTORS'",CENTER="'500@0'",START_TIME=f"'{a}'",STOP_TIME=f"'{b}'",STEP_SIZE="'6h'",OUT_UNITS="'AU-D'",REF_PLANE="'FRAME'",VEC_TABLE="'2'",CSV_FORMAT="'YES'"),timeout=300).text
        if '$$SOE' not in r:print(n,r[:600]);continue
        for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():
            f=l.split(',');o.append([float(f[0])]+[float(x) for x in f[2:8]])
    d=pd.DataFrame(o,columns=['jd','x','y','z','vx','vy','vz']).drop_duplicates('jd');d.to_parquet(f'data/dynamics/jup/{n}.parquet');print(n,len(d),d.jd.min(),d.jd.max())
