"""Gaia positions of the 21 bodies with ADES column names (nothing is submitted)."""
N='nodes/unknown-asteroids-seen-by-gaia/'; src=open(N+'verify.py').read().split("def itf_part")[0].replace('__file__',repr(N+'verify.py')); exec(src); own={g:(s['body'],s['named']) for s in S0 for g in s['gaia']}; R=[]
for sid,g in G.groupby('source_id'):
    t=g.epoch.values-1.550505e-8*(g.epoch.values+JD-2443144.5003725); P=np.radians(g.position_angle_scan.values); al=((g.ra-g.ra.mean())*np.cos(np.radians(g.dec.mean()))*np.sin(P)+(g.dec-g.dec.mean())*np.cos(P)).values*3600; tr=g.transit_id.values; s=[]
    for k in np.unique(tr):
        i=tr==k
        if i.sum()>=4: x=t[i]-t[i].mean(); s.append(((al[i]-np.polyval(np.polyfit(x,al[i],1),x))**2).sum()/(i.sum()-2))
    sg=np.sqrt(max(np.sqrt(np.median(s)) if s else .012,.003)**2+.002**2*np.array([(tr==q).sum() for q in tr])); va,vd=(sg*np.sin(P))**2+(.6*np.cos(P))**2,(sg*np.cos(P))**2+(.6*np.sin(P))**2; c=(sg**2-.36)*np.sin(P)*np.cos(P)
    pos=(g[['x_gaia','y_gaia','z_gaia']].values/(1+1.550505e-8)-PL(t)[:,3])*AU; ti=(pd.Timestamp('2010-01-01')+pd.to_timedelta(t-np.select([t<2008,t<2557],[67.184,68.184],69.184)/86400,unit='D')).strftime('%Y-%m-%dT%H:%M:%S.%f').str[:-3]+'Z'
    for j in range(len(g)): R.append(dict(trkSub=own[sid][0],provID=own[sid][1],source_id=sid,transit_id=tr[j],mode='TDI',stn='258',sys='ICRF_KM',ctr=399,pos1=round(pos[j,0],1),pos2=round(pos[j,1],1),pos3=round(pos[j,2],1),obsTime=ti[j],ra=f'{g.ra.values[j]:.9f}',dec=f'{g.dec.values[j]:.9f}',rmsRA=round(np.sqrt(va[j]),4),rmsDec=round(np.sqrt(vd[j]),4),rmsCorr=round(c[j]/np.sqrt(va[j]*vd[j]),6),rmsAL=round(sg[j],4),scan_pa=round(np.degrees(P[j]),4),mag=round(g.g_mag.values[j],2) if g.g_mag.values[j]>0 else '',band='G'))
d=pd.DataFrame(R).sort_values(['trkSub','obsTime']); d.to_csv(N+'data/gaia_positions.csv',index=False); print(len(d),d.obsTime.min(),d.obsTime.max(),np.hypot(d.pos1,np.hypot(d.pos2,d.pos3)).describe()[['min','max']].to_dict())
