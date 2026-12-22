"""Coordinator check of the missing cluster binaries with OFFICIAL DR4 products only (none of the agent's search code):
share of cluster and field giants with an astrometric orbit or acceleration, or a spectroscopic orbit or trend, in the DPAC tables, matched in G and distance.
The spectroscopic part does not use astrometry at all."""
import sys, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; from scipy.stats import beta
sys.path.insert(0, '.'); from gdr4.tap import tap
s = pd.read_csv('nodes/globular-clusters-lack-wide-binaries/stars.csv.gz'); ids = s.source_id.values
def pull(tab, cols, n=500):
    f = lambda i: tap(f"select {cols} from {tab} where source_id in ({','.join(map(str, ids[i:i+n]))})")
    with ThreadPoolExecutor(3) as ex: return pd.concat(list(ex.map(f, range(0, len(ids), n))), ignore_index=True)
A = pull('gaiadr4.nss_two_body_orbit', 'source_id, solution_type, period, eccentricity, inclination, significance'); print(A.solution_type.value_counts().to_string())
B = pull('gaiadr4.nss_acceleration_astro', 'source_id, solution_type'); C = pull('gaiadr4.nss_non_linear_spectro', 'source_id, solution_type')
G = pull('gaiadr4.gaia_source', 'source_id, parallax, parallax_error, pmra, pmdec, ruwe, radial_velocity, radial_velocity_error, rv_nb_transits')
A.to_parquet('data/clusters/coord_nss_orb.parquet'); G.to_parquet('data/clusters/coord_src.parquet')
s = s.merge(G, on='source_id', how='left'); f = s.cluster == 'FIELD'
sp = A.solution_type.str.startswith('SB') ; ast = A.solution_type.str.contains('Orbital|Astro')
sets = {'astrometric orbit': A[ast].source_id, 'acceleration': B.source_id, 'spectroscopic orbit, any': A[sp].source_id, 'spectroscopic orbit, P > 146 d': A[sp & (A.period > 146)].source_id, 'velocity trend': C.source_id, 'any SB orbit or trend': pd.concat([A[sp].source_id, C.source_id]), 'ruwe > 1.4': s[s.ruwe > 1.4].source_id}
# weights: field reweighted to the clusters in G (0.5 mag) x distance (1.5 kpc) x number of RV transits class
g = lambda d: np.floor(d.phot_g_mean_mag / .5) * 1000 + np.floor(d.D / 1.5) * 10 + np.digitize(d.rv_nb_transits.fillna(0), [1, 10, 20, 35])
s['k'] = g(s); nc, nf = s[~f].k.value_counts(), s[f].k.value_counts(); w = (nc / nf).reindex(s.k).fillna(0).values * f.values; w[~f] = np.isin(s.k[~f], nf.index)
print('%-34s %8s %8s %12s %12s %8s' % ('official DR4 product', 'clusters', 'field', 'clusters %', 'field % (rw)', 'ratio'))
for nm, i in sets.items():
    d = s.source_id.isin(i); a, b = (d & ~f).sum(), (d & f).sum(); pc, pf = (w * d * ~f).sum() / (w * ~f).sum(), (w * d * f).sum() / (w * f).sum(); e = 1 / np.sqrt(max(a, 1)) + 0; print('%-34s %8d %8d %12.2f %12.2f %8.1f  (x/ %.2f)' % (nm, a, b, 100 * pc, 100 * pf, pf / max(pc, 1e-9), np.exp(np.hypot(e, 1 / np.sqrt(max(b, 1))))))
v = s[s.radial_velocity.notna()]; print('stars with velocity: clusters', (v.cluster != 'FIELD').sum(), 'field', (v.cluster == 'FIELD').sum())
