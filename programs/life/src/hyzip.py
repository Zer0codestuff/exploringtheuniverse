"""Read a remote zip on Zenodo by range requests: list(record, name) or open one member without downloading the archive."""
import io,zipfile,requests,time
class R(io.RawIOBase):
    def __init__(s,u,block=1<<20):
        s.u=u; s.S=requests.Session(); r=s.S.get(u,headers={"Range":"bytes=0-0"},timeout=60); r.raise_for_status(); s.n=int(r.headers["Content-Range"].split("/")[1]); s.p=0; s.b=block; s.c={}
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def get(s,a,b):
        for k in range(8):
            try:
                r=s.S.get(s.u,headers={"Range":f"bytes={a}-{b-1}"},timeout=120)
                if r.status_code==206 and len(r.content)==b-a: return r.content
            except requests.RequestException: pass
            time.sleep(3+5*k)
        raise IOError("range")
    def readinto(s,buf):
        n=min(len(buf),s.n-s.p)
        if n<=0: return 0
        if n>=s.b: d=s.get(s.p,s.p+n)
        else:
            i=s.p//s.b
            if i not in s.c:
                if len(s.c)>24: s.c.pop(next(iter(s.c)))
                s.c[i]=s.get(i*s.b,min(s.n,(i+1)*s.b))
            o=s.p-i*s.b; d=s.c[i][o:o+n]
        buf[:len(d)]=d; s.p+=len(d); return len(d)
def zopen(rec,name): return zipfile.ZipFile(io.BufferedReader(R(f"https://zenodo.org/api/records/{rec}/files/{name}/content"),1<<20))
if __name__=="__main__":
    import sys; z=zopen(sys.argv[1],sys.argv[2])
    for i in z.infolist():
        if i.file_size>0: print(f"{i.file_size/1e6:10.2f} {i.compress_size/1e6:10.2f} {i.compress_type} {i.filename}")
