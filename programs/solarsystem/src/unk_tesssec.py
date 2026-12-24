"""In which TESS sectors (1 to 20) does an orbit (grow2_ID.json) lie on a camera? Places at five times of each sector against the TESScut sector service. unk_tesssec.py ID.."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,requests,re,unk_oimg as O
src=open('programs/solarsystem/src/unk_tesswhere.py').read(); exec(re.search(r'S0=\{.*',src)[0])
for a in sys.argv[1:]:
    s=O.orb(int(a)); print(a,'H %.2f'%s['H'])
    for k in S0:
        t=np.linspace(S0[k]+1,S1[k]-1,5)+2457000-2455197.5; ra,de,sg,G=O.eph(s,t)
        if sg.min()>3000 or G.min()>21: continue
        on=[]
        for r,d in zip(ra,de):
            try: on.append(k in [int(x['sector']) for x in requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={r:.4f}&dec={d:.4f}',timeout=60).json()['results']])
            except Exception: on.append(None)
        if any(on): print('  sector',k,'G %.1f to %.1f'%(G.min(),G.max()),'sigma %.0f arcsec'%sg.max(),on,'days %.0f to %.0f'%(t[0]-s['t0'],t[-1]-s['t0']),flush=True)
