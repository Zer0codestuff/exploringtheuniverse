"""Read-only file object over HTTP range requests, for the public JWST copy on S3: only the parts that are used are transferred. Large reads are split over a few connections."""
import io,re,time,urllib.request
from concurrent.futures import ThreadPoolExecutor
S3="https://stpubdata.s3.amazonaws.com/"
def rng(u,a,b):
    err=None
    for k in range(6):
        try:
            d=urllib.request.urlopen(urllib.request.Request(u,headers={"Range":"bytes=%d-%d"%(a,b-1),"User-Agent":"python"}),timeout=60).read()
            if len(d)==b-a: return d
        except Exception as e: err=e
        time.sleep(1+2*k)
    raise IOError("%s %d-%d %s"%(u,a,b,err))
class File(io.RawIOBase):
    def __init__(s,u,size,thr=6,part=8<<20): s.u,s.size,s.p,s.thr,s.part,s.c,s.got=u,size,0,thr,part,{},0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.size+o; return s.p
    def read(s,n=-1):
        a=s.p; b=s.size if n is None or n<0 else min(s.size,a+n)
        if b<=a: return b""
        if b-a<1<<16:
            B=1<<17; out=b""
            for i in range(a//B,(b-1)//B+1):
                if i not in s.c: s.c[i]=rng(s.u,i*B,min(s.size,(i+1)*B)); s.got+=B
                out+=s.c[i]
            d=out[a-a//B*B:][:b-a]
        else:
            q=[(x,min(b,x+s.part)) for x in range(a,b,s.part)]
            with ThreadPoolExecutor(s.thr) as ex: d=b"".join(ex.map(lambda z:rng(s.u,*z),q))
            s.got+=b-a
        s.p=b; return d
    def readinto(s,m): d=s.read(len(m)); m[:len(d)]=d; return len(d)
def ls(prefix):
    "all keys below a prefix with their size"
    out=[]; tok=""
    while 1:
        x=urllib.request.urlopen(S3+"?list-type=2&max-keys=1000&prefix="+prefix+tok,timeout=60).read().decode(); out+=[(k,int(z)) for k,z in re.findall(r"<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>",x)]; m=re.search(r"<NextContinuationToken>([^<]*)<",x)
        if not m: return out
        tok="&continuation-token="+urllib.request.quote(m[1])
def fits(key,size,thr=6):
    from astropy.io import fits as F; f=File(S3+key,size,thr); return F.open(f,memmap=False,lazy_load_hdus=True),f
