"""Dusty star: is its image in Gaia (residual image) elongated? Null: stars of the same brightness and colour within 12 degrees (same scanning law).
Statistic: strength of the second derivative of a round profile along the best angle, after subtraction of the median image of the 40 nearest control stars, in per mille of the star's light."""
import sys,os; sys.path[:0]=["programs/dynamics","."]
import numpy as np,pandas as pd,resimg as R,resbulk as B
from gdr4.tap import tap
S=4404112795931977984; R.OUT="data/life/dusty/imgb"; os.makedirs(R.OUT,exist_ok=True); yy,xx=np.mgrid[:102,:102]; X=(xx-50.5)*30.; Y=(yy-50.5)*30.; r=np.hypot(X,Y); SG=62.
def temp(a): u=X*np.sin(np.radians(a))+Y*np.cos(np.radians(a)); G=np.exp(-r**2/2/SG**2)*900/(2*np.pi*SG**2); return G*(u*u/SG**2-1)/2/SG**2*1.                # change of the image for 1 mas^2 more width along position angle a
box=(r<330)
def quad(im,F):
    A=np.stack([temp(0)[box],temp(90)[box],temp(45)[box]-temp(135)[box],(np.exp(-r**2/2/SG**2)*900/(2*np.pi*SG**2))[box]],1); ok=np.isfinite(im[box]); c=np.linalg.lstsq(A[ok],im[box][ok]/F,rcond=None)[0]; return c      # widths [mas^2] north-south, east-west, cross term, and leftover of the profile
def main():
    d=pd.read_parquet("data/life/heat_all.parquet",columns=["source_id","ra","dec","phot_g_mean_mag","bp_rp","ruwe","parallax"]); q=lambda c:c[c.phot_g_mean_mag.between(12.6,13.0)&c.bp_rp.between(1.0,2.4)&(c.ruwe<1.4)]; d=q(d); k=np.hypot((d.ra-236.97)*np.cos(np.radians(d.dec)),d.dec+1.5); d=d.assign(r=k)[k<14].sort_values("r"); print("stars",len(d),flush=True); d.to_parquet("data/life/dusty/null.parquet"); B.fetch(d.source_id.tolist()+[S],3)
if __name__=="__main__": main()
