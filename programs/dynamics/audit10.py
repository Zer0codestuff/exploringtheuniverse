import numpy as np,pandas as pd,glob
from astropy.io import fits
from astropy.cosmology import Planck18 as P
N='nodes/gaia-dr4-quasar-pairs-hubble-check/';t=pd.read_csv(N+'data/hubble_gaia_table.csv')
has=t.gaia_pair_gain.notna();sh=t[['hubble_share_F475W','hubble_share_F625W']].mean(axis=1)
core=has&(t.gaia_pair_gain>150)&(t.gaia_pair_gain-t.gaia_blur_gain>50)&(t.gaia_reduced_chi2<2)
rule=core&(t.gaia_share>.03)&(t.gaia_sep_mas<450);hp=(t.hubble_gain>1500)&(sh>.03)
print('n',len(t),has.sum(),'hubble pair',hp.sum(),(hp&has).sum(),'both',(rule&hp).sum(),'false',(rule&~hp).sum(),'rules before the two late ones: false',(core&~hp).sum(),t.target[core&~hp].tolist())
print('flags equal table',(rule==t.gaia_pair).all(),(hp==t.hubble_pair).all(),'limit',1-.05**(1/(has&~hp).sum()))
c=['target','hubble_gain','hubble_chi2_two_points','hubble_sep_mas','hubble_share_F475W','hubble_share_F625W','gaia_pair_gain','gaia_blur_gain','gaia_reduced_chi2','gaia_sep_mas','gaia_pa_deg','hubble_pa_deg','gaia_share'];print(t[hp|core][c].round(2).to_string())
print('Hubble threshold robustness: singles with gain 700 to 1500:');print(t[(~hp)&(t.hubble_gain>700)][c].round(2).to_string())
L=pd.read_csv(N+'data/j0111_light_curves.csv');print(L.round(2).to_string())
w=1/((L.e2)**2+(1e-9));from scipy.optimize import minimize_scalar
f=lambda r:(((L.F2-r*L.F1)**2)/(L.e2**2+r*r*L.e1**2)).sum();s=minimize_scalar(f,bounds=(.01,1),method='bounded');print('const ratio',s.x,'chi2',s.fun,'red',s.fun/(len(L)-1))
for n,F,e in(('A',L.F1,L.e1),('B',L.F2,L.e2)):m=np.average(F,weights=1/e**2);print(n,m,'red chi2 const',(((F-m)/e)**2).sum()/(len(L)-1),'rms',F.std()/m,'half-year means',[(round(k,1),round(np.average(g[n_],weights=1/g[e_]**2),0),round((1/g[e_]**2).sum()**-.5,0)) for n_,e_ in[('F1','e1') if n=='A' else ('F2','e2')] for k,g in L.groupby((L.year*2).round()/2)])
print('corr',np.corrcoef(L.F1,L.F2)[0,1])
for z,s_ in((1.7637,68.6),(2.19,216.6)):print(z,s_/1000*P.kpc_proper_per_arcmin(z).value/60)
d=fits.open(N+'cache/C_map.fits');h=d[0].header;I=np.squeeze(d[0].data);print(I.shape,h['CDELT1']*3.6e6,h.get('BMAJ',0)*3.6e6,h.get('BMIN',0)*3.6e6,h.get('OBJECT'),h.get('DATE-OBS'));y,x=np.unravel_index(np.nanargmax(I),I.shape);print('peak',I.max(),x,y,'field mas',I.shape[1]*abs(h['CDELT1'])*3.6e6,'rms edge',np.nanstd(I[:100,:100]))
