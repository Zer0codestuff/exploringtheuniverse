"""TESS sector 10, camera 2, CCD 1 to 3: 30-minute images from 2019-04-03.0 to 04-07.0 (public bucket), kept as background-subtracted float32 arrays with WCS headers."""
import numpy as np,requests,re,io,os,sys,warnings; from concurrent.futures import ThreadPoolExecutor; from astropy.io import fits; from scipy.ndimage import median_filter,zoom; warnings.filterwarnings('ignore')
O='data/solarsystem/unk/neo/tess/'; os.makedirs(O,exist_ok=True); B='https://stpubdata.s3.amazonaws.com/'
def lst(day,c): return re.findall(r'<Key>([^<]*ffic\.fits)</Key>',requests.get(B,params={'list-type':2,'prefix':f'tess/public/ffi/s0010/2019/{day:03d}/2-{c}/'},timeout=60).text)
def one(k):
    n=O+k.split('/')[-1][:-5]+'.npz'
    if os.path.exists(n): return 0
    for a in range(4):
        try:
            h=fits.open(io.BytesIO(requests.get(B+k,timeout=200).content)); d=h[1].data[0:2048,44:2092].astype('f4'); H=h[1].header; q=H.get('DQUALITY',h[0].header.get('DQUALITY',0)); s=d[:2048,:2048].reshape(64,32,64,32).transpose(0,2,1,3).reshape(64,64,-1); b=np.percentile(s,30,axis=2); b=zoom(median_filter(b,5),32,order=1); np.savez(n,d=(d-b).astype('f4'),t0=H['TSTART'],t1=H['TSTOP'],q=q,bg=np.median(b),hdr=H.tostring()); return 1
        except Exception as e: err=e
    print(k,err,flush=True); return -1
if __name__=='__main__':
    K=[k for day in map(int,sys.argv[1].split(',')) for c in map(int,sys.argv[2].split(',')) for k in lst(day,c)]; print(len(K),'files',flush=True)
    with ThreadPoolExecutor(4) as e: R=list(e.map(one,K))
    print('new',R.count(1),'failed',R.count(-1))
