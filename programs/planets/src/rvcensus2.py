"""Census. h = false quadratic coefficient per km/s. Best velocity: valid gaia_source value, else unknown."""
import numpy as np, pandas as pd
pd.set_option('display.width',260)
d=pd.read_parquet('data/planets/rvc/bend.parquet').merge(pd.read_parquet('data/planets/rvc/vel.parquet'),on='source_id',how='left',suffixes=('','_v'))
d['h']=d.k/2; d['verr']=d.par/d.h; d['everr']=d.spar/d.h; d['vperp']=d.per/d.h
d['corr']=(d.rv_used.fillna(0).astype(int)&2)>0
d['vu']=d.v_used.where(d.v_used.notna(),d.rv_used_single.where(d['corr'])).astype(float)
print('solutions',len(d),'stars',d.source_id.nunique(),'| corrected with a velocity',(d.vu.notna()&(d.vu!=0)).sum(),'| none or zero',(d.vu.isna()|(d.vu==0)).sum())
print(d.groupby(['table','kind']).agg(n=('h','size'),used=('vu',lambda x:(x.notna()&(x!=0)).sum()),zero=('vu',lambda x:(x==0).sum()),bit=('corr','sum')))
d['used0']=d.vu.fillna(0)
good=d.radial_velocity.notna()
# 1: velocity used against the published valid one, or never validated
d['dv']=np.where(good,d.used0-d.radial_velocity,np.nan)
d['term']=2*d.h*abs(d.dv); d['sacc']=2*d.spar                      # as accelerations, mas/yr2
a=d[(d.kind=='acc')]
print('\nA. valid velocity known: false term >3 errors of the acceleration:',((a.term>3*a.sacc)).sum(),'of',a.dv.notna().sum())
print(a[a.term>3*a.sacc][['source_id','table','type','plx','mu','used0','radial_velocity','term','sacc','par','per','ang']].round(4).to_string())
o=d[(d.kind=='orb')&(d.dv.abs()>0)]; o=o.assign(share=o.dv*o.h/o.par)
print('\nB. orbits, valid velocity known: false bend at least 30% of the bend of the orbit along the motion, orbit straight (R2>0.5):')
print(o[(o.share.abs()>.3)&(o.R2>.5)][['source_id','table','type','plx','mu','used0','radial_velocity','share','par','per','R2','ang','period','signif']].round(4).to_string())
b=d[~good&(d.used0!=0)]
print('\nC. velocity used but none published:',len(b),'stars',b.source_id.nunique()); b=b.assign(term=2*b.h*abs(b.used0),sacc=2*b.spar)
print(b[(b.term>3*b.sacc)|((b.kind=='orb')&(b.R2>.5)&(b.h*b.used0.abs()>.3*b.par.abs()))].sort_values('term',ascending=False)[['source_id','type','kind','plx','mu','used0','term','sacc','par','per','R2','ang','verr','everr','period','signif']].round(4).to_string())
z=d[~good&(d.used0==0)]
z=z.assign(term=2*z.h*200,sacc=2*z.spar)
print('\nD. no velocity at all:',len(z),'stars',z.source_id.nunique(),'; a true velocity of 200 km/s would exceed 3 errors in',((z.kind=='acc')&(z.term>3*z.sacc)).sum(),'accelerations')
def ex(z,lab):
    s=z[(z.R2>.8)]
    al=(s.verr.abs()<600)&(s.verr.abs()>3*s.everr)&(s.vperp.abs()<np.maximum(3*s.everr,.1*s.verr.abs()))
    sw=(s.vperp.abs()<600)&(s.vperp.abs()>3*s.everr)&(s.verr.abs()<np.maximum(3*s.everr,.1*s.vperp.abs()))
    print(f'{lab}: bend along the motion only and implied error 3 sigma to 600 km/s: {al.sum()} (control, across the motion: {sw.sum()}) of {len(s)}'); return s[al]
print(ex(z,'D')[['source_id','type','kind','phot_g_mean_mag','plx','mu','verr','everr','vperp','period','signif']].round(2).to_string())
w=ex(d[good],'E. valid velocity used')
print(w[['source_id','type','kind','phot_g_mean_mag','plx','mu','used0','radial_velocity','radial_velocity_error','verr','everr','vperp','period','signif']].round(2).to_string())
