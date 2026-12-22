import sys,numpy as np,pandas as pd
z=np.load(sys.argv[1]); d=pd.DataFrame(z['x'],columns=z['cols']); mad=lambda x:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
d=d[(d.f<3)&(d.a>1.8)&(d.a<4)]; print(len(d)); q=[.5,.75,.9,.97,.99,.999,1]
for a in ['k_S','n_S','k3_S','n3_S','rchi2','eA1s','eA2s','eA3s']: print(a,d[a].quantile(q).round(2).tolist())
for a,b in (('A1s','n_A1'),('A2s','n_A2'),('A3s','n_A3')): z_=d[a]/d['e'+a]; print(a,'real',round(mad(z_),3),'med',round(np.nanmedian(z_),3),'null',round(mad(d[b]),3),z_.abs().quantile(q).round(1).tolist(),d[b].abs().quantile(q).round(1).tolist())
g=d[d.i_S.notna()]; print('inj recover slope',np.nanmedian(g.i_T/g.i_dv), 'dt',np.nanmedian(np.abs(g.i_t-g.i_t2)),'A2 inj',np.nanmedian(g.iA2r/g.iA2),mad((g.iA2r-g.iA2)/g.iA2e))
print(d[['smin','s_med','smed_gaia']].quantile([.05,.25,.5,.75,.95]).round(1).to_string()); print(d.sort_values('k_S')[['num','H','a','f','nG','ngp','ngdrop','rchi2','A2s','eA2s','k_t','k_S','k_T','k_eT','k3_S','n_S']].tail(12).round(2).to_string())
d['z2']=(d.A2s/d.eA2s).abs(); print(d.sort_values('z2')[['num','H','a','f','nG','ngp','ngdrop','rchi2','A2s','eA2s','A3s','eA3s','A1s','eA1s','A2g','eA2g','k_t','k_S','k_T','k_eT']].tail(12).round(2).to_string())
