"""List every file of a DR4 bulk prefix (S3 listing, paginated) -> parquet(key,size)."""
import sys, re, requests, pandas as pd
def listing(prefix):
    out=[]; m=""
    while True:
        r=requests.get("https://gaia-dr4.eu-1.cdn77-storage.com/",params=dict(prefix=prefix,marker=m),timeout=120); x=r.text
        k=re.findall(r"<Contents><Key>([^<]+)</Key>.*?<Size>(\d+)</Size>",x)
        out+=[(a,int(b)) for a,b in k]
        if "<IsTruncated>true" not in x or not k: break
        m=k[-1][0]
    return pd.DataFrame(out,columns=["key","size"])
if __name__=="__main__":
    d=listing(sys.argv[1]); d.to_parquet(sys.argv[2]); print(len(d),d['size'].sum()/1e12); print(d.head(3).to_string()); print(d['size'].describe())
