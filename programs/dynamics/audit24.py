"""Audit of laser-lines-250-million-stars: strength of the unexplained line by telescope and CCD row (from transit_id: bits 12-14 row, 15-16 field of view), by time, and a trials test over all wavelengths"""
import sys,numpy as np,pandas as pd
N='nodes/laser-lines-250-million-stars/';sys.path.insert(0,N+'lib');import visits as V
d=pd.read_parquet('data/dynamics/laser_ep.parquet').sort_values('obs_time_rv').reset_index(drop=True);t=d.transit_id.astype('int64').values;d['row']=(t>>12)&7;d['fov']=(t>>15)&3;d['ac']=t&4095
f=np.stack([V.arr(x) for x in d.flux]);e=np.abs(np.stack([V.arr(x) for x in d.flux_error]));print('visits',len(d),'rows',d.row.value_counts().sort_index().to_dict(),'fov',d.fov.value_counts().to_dict(),'ccds',d.combined_ccds.value_counts().to_dict(),'contaminated',d.is_contaminated.astype(str).value_counts().to_dict(),'deblended',(d.deblended_ccds>0).sum())
Z=V.zmap(f,e);b=(V.LINES[5266564936456656128]-846)/.025;j=int(b);z=Z[:,j]*(1-b+j)+Z[:,j+1]*(b-j)
w=846+.025*np.arange(f.shape[1]);G=np.exp(-.5*((np.arange(f.shape[1])-b)/(3/2.3548))**2);am=[];se=[]
for i in range(len(f)):
    ok=np.isfinite(f[i])&np.isfinite(e[i])&(e[i]>0)&(abs(np.arange(f.shape[1])-b)<20);c=np.nanmedian(f[i][ok&(abs(np.arange(f.shape[1])-b)>5)]) if ok.sum()>12 else np.nan;iv=1/np.where(ok,e[i],1)**2*ok;am.append((G*(f[i]-c)*iv)[ok].sum()/max((G*G*iv).sum(),1e-9)/c if ok.sum()>12 else np.nan);se.append((G*G*iv).sum()**-.5/c if ok.sum()>12 else np.nan)
d['z']=z;d['a']=am;d['s']=se;d=d[np.isfinite(d.z)&np.isfinite(d.a)]
def s(k,nm):x=d[k];iv=1/x.s**2;m=(x.a*iv).sum()/iv.sum();print(f'   {nm:14s} visits {len(x):2d}  line {100*m:5.1f} +- {100*iv.sum()**-.5:.1f}% of the light   sum of z {x.z.sum()/len(x)**.5:.2f}');return m,iv.sum()**-.5
o=[]
for r in sorted(d.row.unique()):o.append(s(d.row==r,f'row {r}'))
for r in sorted(d.fov.unique()):o.append(s(d.fov==r,f'telescope {r}'))
for r in sorted(d.row.unique()):
    for q in sorted(d.fov.unique()):
        if ((d.row==r)&(d.fov==q)).sum()>1:s((d.row==r)&(d.fov==q),f'row {r} tel {q}')
m,se_=s(d.z>-99,'all');nr=d.row.nunique();c=sum(((a-m)/b_)**2 for a,b_ in o[:nr]);from scipy.stats import chi2;print('same strength in all rows: chi2',round(c,2),'for',nr-1,'p',round(chi2.sf(c,nr-1),2))
print('visit scatter chi2 per visit',round((((d.a-m)/d.s)**2).sum()/(len(d)-1),2),'share of visits with positive line',round((d.a>0).mean(),2))
# leave out the best 5 visits
x=d.sort_values('z').iloc[:-5];print('without the 5 best visits: sum of z',round(x.z.sum()/len(x)**.5,2));A=np.nansum(Z,0)/np.sqrt(np.isfinite(Z).sum(0));print('strongest other peaks in the summed visits',np.round(np.sort(A[np.r_[20:845,857:940]])[-4:],1),'dips',np.round(np.sort(A[20:940])[:3],1))
