"""Goal "which of Gaia's small orbits are real": every DR4 astrometric orbit with a small mass function (all solution types, main and supplementary tables), masses, velocities per star. -> data/planets/orb/{orb,mass}.parquet    usage: orbsel.py orb|mass|rv"""
import sys; sys.path[:0] = ['.', 'programs/clusters/src']; import re, time, requests, numpy as np, pandas as pd, fsspec, pyarrow.parquet as pq; from concurrent.futures import ThreadPoolExecutor; H = 'https://cdn.gea.esac.esa.int/Gaia/gdr4/'; D = 'data/planets/orb/'
C = 'source_id solution_type original_solution_types significance gof flags bic efficiency astrometric_n_good_obs_al ra dec parallax parallax_error pmra pmdec period period_error t_periastron t_periastron_error eccentricity eccentricity_error inclination inclination_error arg_periastron arg_periastron_error pos_ascending_node semi_major_axis semi_major_axis_error rv_used rv_used_in_astrometry semi_amplitude_primary semi_amplitude_primary_error bootstrap_probability tuwe astrometric_jitter'.split()
def scan(t, keep, cols, nt=6):
    u = H + t + '/'; L = re.findall(r'data/\S+?\.parquet', requests.get(u + '_data_file_sizes.txt', timeout=60).text); fs = fsspec.filesystem('http', block_size=2 ** 20); t0 = time.time(); n = [0]
    def go(x):
        for a in range(6):
            try:
                with fs.open(u + x, cache_type='readahead') as h: p = pq.ParquetFile(h); d = p.read([c for c in cols if c in p.schema_arrow.names]).to_pandas()
                n[0] += 1
                if n[0] % 300 == 0: print(t, n[0], len(L), f'{time.time() - t0:.0f}s', flush=True)
                return d[keep(d)]
            except Exception as e: err = str(e)[:150]; time.sleep(3 * 2 ** a)
        print('ERR', x, err, flush=True); return None
    with ThreadPoolExecutor(nt) as ex: R = [y for y in ex.map(go, L) if y is not None and len(y)]
    return pd.concat(R, ignore_index=True)
if __name__ == '__main__' and sys.argv[1] == 'orb':
    f = lambda d: (d.semi_major_axis > 0) & (d.parallax > 0) & ((d.semi_major_axis / d.parallax) ** 3 / (d.period / 365.25) ** 2 < .02)
    a = pd.concat([scan('Non-single_stars/NssTwoBodyOrbit', f, C).assign(tab='main'), scan('Non-single_stars/NssTwoBodyOrbitSupp', f, C).assign(tab='supp')], ignore_index=True); a.to_parquet(D + 'orb.parquet'); print(len(a), a.source_id.nunique()); print(a.groupby(['tab', 'solution_type']).size().to_string()); print('ORB DONE')
if __name__ == '__main__' and sys.argv[1] == 'mass':
    I = np.sort(pd.read_parquet(D + 'orb.parquet', columns=['source_id']).source_id.unique()); f = lambda d: np.isin(d.source_id.values, I); c = 'source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio combination_method m1_ref exoplanet_candidate_hrd_proba lowmass_candidate_hrd_proba'.split(); m = pd.concat([scan('Non-single_stars/' + t, f, c).assign(tab=l) for t, l in (('NssMasses', 'main'), ('NssMassesSupp', 'supp'))], ignore_index=True); m.to_parquet(D + 'mass.parquet'); print(len(m), m.combination_method.value_counts().to_dict()); print('MASS DONE')
if __name__ == '__main__' and sys.argv[1] == 'rv':                  # epoch errors and number of transits for the forecast; no scatter column, that would open the test
    I = np.sort(pd.read_parquet(D + 'orb.parquet', columns=['source_id']).source_id.unique()); f = lambda d: np.isin(d.source_id.values, I) & (d.rv_nb_transits > 5).values; m = scan('All-source/AllSourceRvs', f, 'source_id rv_nb_transits rv_mean_of_errors_robust grvs_mag rv_assumed_sb2 vbroad rv_template_teff rv_template_logg'.split()); m.to_parquet(D + 'rv.parquet'); print(len(m)); print('RV DONE')
if __name__ == '__main__' and sys.argv[1] == 'heavy':               # mass function 0.02 to 0.08, for low mass hosts of brown dwarf pairs (goal B2)
    f = lambda d: (d.semi_major_axis > 0) & (d.parallax > 2) & ((d.semi_major_axis / d.parallax) ** 3 / (d.period / 365.25) ** 2).between(.02, .08)
    a = pd.concat([scan('Non-single_stars/NssTwoBodyOrbit', f, C).assign(tab='main'), scan('Non-single_stars/NssTwoBodyOrbitSupp', f, C).assign(tab='supp')], ignore_index=True); I = np.sort(a.source_id.unique()); g = lambda d: np.isin(d.source_id.values, I); m = pd.concat([scan('Non-single_stars/' + t, g, 'source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio combination_method m1_ref'.split()) for t in ('NssMasses', 'NssMassesSupp')], ignore_index=True).drop_duplicates('source_id').set_index('source_id'); a = a.join(m, on='source_id'); a.to_parquet('data/planets/bd/heavy.parquet'); print(len(a), (a.m1 < .5).sum()); print('HEAVY DONE')
