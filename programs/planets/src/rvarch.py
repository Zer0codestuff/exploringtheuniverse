"""Download CARMENES DR1 per-star CSV files and the HARPS RVBank (VizieR CfA mirror) into data/planets/rv."""
import requests, re, os, html, sys, urllib.parse
from concurrent.futures import ThreadPoolExecutor
D = 'data/planets/rv/'; os.makedirs(D + 'carm', exist_ok=True); B = 'http://carmenes.cab.inta-csic.es/gto/'
def carm():
    t = requests.get(B + 'jsp/dr1Public.jsp', timeout=60).text; ids = sorted({x.strip() for x in re.findall(r'id=\s*([^"]*?SERVAL%2BRACOON\.csv)\s*"', t)}); print(len(ids), 'CARMENES files', flush=True)
    def go(i):
        n = urllib.parse.unquote(i); p = D + 'carm/' + n
        if os.path.exists(p): return
        for u in (i, '%09' + i + '%09'):
            try: r = requests.get(B + 'getDR1DataPublic.action?id=' + u, timeout=90)
            except requests.RequestException: continue
            if r.ok and b',' in r.content[:2000] and b'<html' not in r.content[:300].lower(): open(p, 'wb').write(r.content); return
        print('fail', n, r.status_code, r.content[:80], flush=True)
    with ThreadPoolExecutor(3) as ex: list(ex.map(go, ids))
    print('carm', len(os.listdir(D + 'carm')), flush=True)
def bank():
    r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/636/A74/rvbank&-out.max=9999999&-out=Name,BJD,DRVmlcnzp,e_DRVmlcnzp,CRX,dLW,Halpha,FWHMDRS,BIS', timeout=1500); open(D + 'rvbank.tsv', 'wb').write(r.content); print('rvbank', len(r.content), flush=True)
with ThreadPoolExecutor(2) as ex: [f.result() for f in [ex.submit(carm), ex.submit(bank)]]
