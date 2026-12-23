"""Is the DR4 designation of a source only an older name of the body that fits? JPL small-body database, every designation of both. unk_alias.py -> alias.json"""
import requests,json,os,time,re,pandas as pd; from concurrent.futures import ThreadPoolExecutor
D='data/solarsystem/unk/'; F=D+'alias.json'
def sb(d):
    for a in range(4):
        try:
            r=requests.get('https://ssd-api.jpl.nasa.gov/sbdb.api',params={'des':d,'alt-des':1},timeout=60)
            j=r.json()
            if 'object' in j: o=j['object']; return dict(spk=o['spkid'],name=o['fullname'],alt=[list(x.values())[0] for x in o.get('des_alt',[])])
            if r.status_code in (200,300,404): return dict(spk=None,name=j.get('message','?'),alt=[])
        except Exception: pass
        time.sleep(3)
    return None
if __name__=='__main__':
    w=pd.read_csv(D+'wrong_names.csv'); C=json.load(open(F)) if os.path.exists(F) else {}; q=set(w.denomination.str.upper())
    for r in w[w.kind.str.contains('asteroid')].really.dropna(): q.add(r[1:r.index(')')] if r.startswith('(') else r)
    q=sorted(q-set(C)); print(len(q))
    with ThreadPoolExecutor(1) as e:
        for i,(k,v) in enumerate(zip(q,e.map(sb,q))):
            if v: C[k]=v
            if i%50==0: json.dump(C,open(F,'w'))
    json.dump(C,open(F,'w')); print('done',len(C))
