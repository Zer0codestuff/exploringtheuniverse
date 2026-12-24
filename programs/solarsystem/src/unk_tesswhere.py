"""Unmatched tracks that TESS saw within 4 days: sector of the TESScut service at the Gaia place against the sector dates."""
import sys; import pandas as pd,numpy as np,requests; D='data/solarsystem/unk/'; c=pd.read_csv(D+'class.csv'); c=c[~c.known&(c.t0>3125)]
S0={1:1325.3,2:1354.1,3:1385.9,4:1410.9,5:1437.8,6:1465.2,7:1491.6,8:1517.3,9:1543.2,10:1569.4,11:1596.8,12:1624.9,13:1653.9,14:1683.3,15:1711.4,16:1738.6,17:1764.7,18:1790.7,19:1816.1,20:1842.5}; S1={1:1353.2,2:1381.5,3:1406.2,4:1436.9,5:1464.4,6:1490.1,7:1516.1,8:1542.0,9:1568.5,10:1595.7,11:1623.9,12:1652.9,13:1682.4,14:1710.2,15:1737.4,16:1763.3,17:1789.7,18:1815.0,19:1841.1,20:1868.8}
for r in c.sort_values('G').itertuples():
    t=r.t0+2455197.5-2457000; j=requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={r.ra}&dec={r.dec}',timeout=60).json()['results']; s=[(int(x['sector']),x['camera'],x['ccd']) for x in j if int(x['sector'])<=20]; near=[(a,b,k,round(max(S0[a]-t,t-S1[a],0),1)) for a,b,k in s if max(S0[a]-t,t-S1[a])<6]
    print(r.source_id,'G %.2f'%r.G if r.G==r.G else 'G  ?  ','t %.1f'%t,'lat %.0f'%r.eclat,'ntr',r.ntr,'H %.1f'%r.H50,near)
