"""Join a blind-search table with every published solution and print the ranking. usage: show.py table.parquet [nrows] [min_z]"""
import sys; import pandas as pd, numpy as np
O = 'programs/planets/out/'
def known():
    K = {}
    def add(ids, tag):
        for i, t in zip(ids, tag): K.setdefault(int(i), []).append(str(t))
    c = pd.read_parquet(O + 'cand.parquet'); add(c.source_id, 'CAND:' + c.solution_type.astype(str))
    for t in ('nss_two_body_orbit', 'nss_two_body_orbit_supp', 'nss_multiple_orbits', 'nss_multiple_orbits_supp'):
        d = pd.read_parquet(O + t + '.parquet'); add(d.source_id, t[4:7] + ('s' if 'supp' in t else '') + ':' + d.solution_type.astype(str).str.replace('Orbital', 'Orb') + ' ' + d.period.astype(float).round(0).astype(str))
    for t in ('nss_acceleration_astro', 'nss_acceleration_astro_supp'):
        d = pd.read_parquet(O + t + '.parquet'); add(d.source_id, 'acc:' + d.solution_type.astype(str))
    for t in ('rv_constrained_single_systems', 'rv_constrained_multiple_systems', 'rv_combined_orbital_solutions'):
        d = pd.read_parquet(O + t + '.parquet'); add(d.source_id, [t[:14]] * len(d))
    return K
if __name__ == '__main__':
    R = pd.read_parquet(sys.argv[1]); K = known(); R['known'] = [' | '.join(K.get(int(s), []))[:70] for s in R.sid]
    q = R[(R.rms1 < 3 * R.se)].sort_values('lfap'); pd.set_option('display.width', 300)
    print(len(R), len(q)); c = 'sid name mult G C plx M n rms0 rms1 S lfap P0 P e a mc inc S_sa S_acc alpha ruwe known'.split(); print(q[c].head(int(sys.argv[2]) if len(sys.argv) > 2 else 50).round(2).to_string(index=False))
