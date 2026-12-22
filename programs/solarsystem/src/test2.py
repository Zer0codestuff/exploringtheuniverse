import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
c=duckdb.connect()
q=c.execute("select * from 'data/solarsystem/obs/SsoObservation_00_001.parquet' where astrometric_outcome_ccd=1 and al_pos_info=2 order by source_id desc, epoch limit 200000").df()
q=q[q.groupby('source_id').epoch.transform('count')>300]
eph=E.Eph(ast=False)
g=q.iloc[::4000]
t=g.epoch.values; earG=g[['x_gaia','y_gaia','z_gaia']].values-g[['x_gaia_geocentric','y_gaia_geocentric','z_gaia_geocentric']].values
sun,vs,ear,ve=eph.sunearth(t)
d=(earG-ear.T)*E.AU; print('Earth INPOP-DE440 km',d[:8]); print('mean',d.mean(0),'std',d.std(0)); 
# time shift equivalent
print('dt s', ((d/E.AU)*ve.T).sum(1)/(ve.T**2).sum(1)*86400)
print('epoch-epoch_utc s',((g.epoch-g.epoch_utc)*86400).values[:8])
print('phase',g.phase_angle.values[:5])
# doc PA check: direction of along-scan motion vs residual combos
al=g.ra_orbit_residual*np.sin(np.radians(g.position_angle_scan))+g.dec_orbit_residual*np.cos(np.radians(g.position_angle_scan)); print(np.c_[al.values,g.al_orbit_residual.values][:6])
