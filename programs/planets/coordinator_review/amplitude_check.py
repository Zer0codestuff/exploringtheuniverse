"""Coordinator check of the small-orbit node with a different observable: the scatter of the velocities published in gaiadr4.all_source_rvs,
minus the mean error in quadrature, compared with the scatter that the published orbit predicts (K times a factor from phases drawn at random).
No epoch velocities and none of the agent's code are used."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, '.')
from gdr4 import tap
T = pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz')
B = T[(T.solution_type == 'Orbital') & T.mass_if_dark_mjup.between(13, 80) & (T.strict == 0) & T.significance.between(10, 40) & (T.expected_sn > 3) & (T.eccentricity < .8)]
rng = np.random.default_rng(1)
def pred_std(e, w):                                     # standard deviation of cos(nu + w) over uniform mean anomaly
    M = rng.uniform(0, 2 * np.pi, 4000); E = M.copy()
    for _ in range(60): E = M + e * np.sin(E)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); return np.cos(nu + w).std()
for k, u in {'1500 to 2000 d': B[B.period_d.between(1500, 2000)], '500 to 1000 d': B[B.period_d.between(500, 1000)]}.items():
    D = []
    for part in np.array_split(u.sample(min(900, len(u)), random_state=11).source_id.values, 3):
        ids = ','.join(map(str, part))
        g = tap.tap(f"select source_id, rv_std_dev_robust, rv_mean_of_errors_robust, rv_nb_transits from gaiadr4.all_source_rvs where source_id in ({ids})")
        o = tap.tap(f"select source_id, parallax, period, eccentricity, inclination, arg_periastron, semi_major_axis from gaiadr4.nss_two_body_orbit where solution_type = 'Orbital' and source_id in ({ids})")
        D.append(g.merge(o, on='source_id'))
    d = u[['source_id', 'verdict', 'lambda']].merge(pd.concat(D), on='source_id')
    d['K'] = 29.785 * d.semi_major_axis / d.parallax / (d.period / 365.25) * np.sin(np.radians(d.inclination)) / np.sqrt(1 - d.eccentricity ** 2)
    d['s'] = d.K * [pred_std(e, np.radians(w)) for e, w in zip(d.eccentricity, d.arg_periastron)]
    d['x'] = d.rv_std_dev_robust ** 2 - d.rv_mean_of_errors_robust ** 2; d['r'] = np.sign(d.x) * np.sqrt(d.x.abs()) / d.s
    print(k, 'stars', len(u), 'read', len(d))
    for lo in (0, 1, 2, 3):
        q = d[(d.s > lo * d.rv_mean_of_errors_robust) & d.r.notna()]
        print('   predicted scatter > %d errors: %3d stars, median measured/predicted %.2f, share above 0.6: %.2f' % (lo, len(q), q.r.median(), (q.r > .6).mean()), q.groupby('verdict').r.agg(['size', 'median']).round(2).to_dict('index'))
