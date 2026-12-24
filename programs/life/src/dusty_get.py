"""Follow-up of the dusty star 4404112795931977984: all public infrared photometry in time (IRSA)."""
import requests,io,pandas as pd
from astropy.io import ascii
U="https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"; ra,dec=236.969,-1.4989
import sys; sys.path.insert(0,"gdr4")
def get(cat,rad,name,ra=ra,dec=dec):
    for t in range(4):
        try:
            r=requests.get(U,params=dict(catalog=cat,spatial="cone",radius=str(rad),radunits="arcsec",objstr=f"{ra} {dec}",outfmt="1",selcols=""),timeout=300)
            if r.ok and "|" in r.text: break
        except Exception as e: print(cat,repr(e)[:80])
    open(f"data/life/dusty/{name}.tbl","w").write(r.text)
    try: d=ascii.read(r.text,format="ipac").to_pandas(); d.to_parquet(f"data/life/dusty/{name}.parquet"); print(name,len(d)); return d
    except Exception as e: print(name,repr(e)[:100],r.text[:300])
if __name__=="__main__":
    d=get("fp_psc",5,"2mass") 
    for c,r,n in(("allwise_p3as_psd",10,"allwise"),("allwise_p3as_mep",3,"mep"),("allsky_4band_p1bs_psd",3,"w4band"),("allsky_3band_p1bs_psd",3,"w3band"),("allsky_2band_p1bs_psd",3,"w2band"),("neowiser_p1bs_psd",3,"neowise"),("akari_irc",10,"akari_irc"),("akari_fis",60,"akari_fis"),("iraspsc",60,"iras_psc"),("irasfsc",60,"iras_fsc"),("iraspscr",60,"iras_r")):
        x=get(c,r,n)
