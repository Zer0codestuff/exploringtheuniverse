"""Re-derives the headline numbers from public data: orbits from the Gaia DR4 bulk files, gold sample flag from the archive, epoch velocities from the bulk files (nothing cached).
usage: verify.py [stars per class, default 900]   Network use a few GB, about 10 minutes."""
import io, os, re, sys, time, numpy as np, pandas as pd, requests, fsspec, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
from datafusion import SessionContext, SessionConfig
from datafusion.object_store import Http
HERE = os.path.dirname(os.path.abspath(__file__)); HOST = 'https://cdn.gea.esac.esa.int'; BULK = HOST + '/Gaia/gdr4/'; NS = 200; rng = np.random.default_rng(7); t0 = time.time(); bad = []
def check(name, ok, text): print(('PASS ' if ok else 'FAIL ') + name + ': ' + text, flush=True); None if ok else bad.append(name)
def say(*x): print(f'[{time.time() - t0:4.0f} s]', *x, flush=True)
def tap(q):
    for k in range(6):
        try: r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300); r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e: err = e; time.sleep(10 * (k + 1))
    raise err
COL = 'source_id solution_type parallax period t_periastron eccentricity inclination arg_periastron semi_major_axis semi_major_axis_error'.split()
def scan(t, ids):
    u = BULK + f'Non-single_stars/{t}/'; L = re.findall(r'data/\S+?\.parquet', requests.get(u + '_data_file_sizes.txt', timeout=60).text); fs = fsspec.filesystem('http', block_size=2 ** 20)
    def go(x):
        for k in range(6):
            try:
                with fs.open(u + x, cache_type='readahead') as h: d = pq.ParquetFile(h).read(COL).to_pandas()
                return d[np.isin(d.source_id.values, ids)]
            except Exception as e: err = e; time.sleep(3 * 2 ** k)
        raise err
    with ThreadPoolExecutor(6) as ex: return pd.concat(list(ex.map(go, L)), ignore_index=True)
def velocities(ids):
    T = 'RvsEpochParametersSingle'; C = 'source_id,rv_validity_flag,rv_assumed_sb2,radial_velocity,radial_velocity_error,obs_time_rv,obs_time_bary_corr'; u = f'{BULK}Spectroscopy/{T}/'; K = sorted(set(re.findall(rf'{T}_[0-9a-bA-B]\d*_\d+_\d+\.parquet', requests.get(u + '_data_file_sizes.txt', timeout=60).text))); reg = {}
    for k in K: reg.setdefault(k.split('_')[1].lower(), []).append(k)
    J = {}
    for s in map(int, ids):                                        # HEALPix region of a source: base pixel in hex, then base-4 digits
        x = (s >> 35) & ((1 << 24) - 1); c = '0123456789ab'[s >> 59] + ''.join(str((x >> (22 - 2 * i)) & 3) for i in range(6)); r = next((c[:n] for n in range(1, 8) if c[:n] in reg), None)
        for k in reg.get(r, []): J.setdefault(k, []).append(s)
    p = 'datafusion.execution.parquet.'; c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')); c.register_object_store('https://', Http(HOST), 'cdn.gea.esac.esa.int')
    def go(a):
        k, s = a; m = k.split('_')
        for q in range(6):
            try: n = 't' + re.sub(r'\W', '_', k) + str(q); c.register_parquet(n, f'{u}data/region={m[1]}/sector_{m[2]}/{k}'); d = c.sql(f"select {C} from {n} where source_id in ({','.join(map(str, s))})").to_pandas(); c.deregister_table(n); return d
            except Exception as e: err = e; time.sleep(2 * 2 ** q)
        raise err
    with ThreadPoolExecutor(4) as ex: return pd.concat(list(ex.map(go, J.items())), ignore_index=True)
def true_anomaly(M, e):
    E = M + e * np.sin(M)
    for _ in range(80): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
def star(v, er, t, r):
    er = np.hypot(er, .1); med = np.median(v); g = np.abs(v - med) < 5 * np.maximum(er, 1.4826 * np.median(np.abs(v - med))); v, er, t = v[g], er[g], t[g]; n = len(v)
    if n < 6: return None
    u = er ** -2; w = u.sum(); ph = np.r_[0, rng.uniform(.05, .95, NS)][:, None]; e = min(r.eccentricity, .995); om = np.radians(r.arg_periastron); m = np.cos(true_anomaly(2 * np.pi * (((t[None] - r.t_periastron) / r.period + ph) % 1), e) + om); v = v - (u * v).sum() / w; m = (m - (m * u).sum(1, keepdims=True) / w) * r.K
    A = (m * m * u).sum(1); B = (m * u * v).sum(1); c0 = (u * v * v).sum(); f = np.maximum((c0 - B ** 2 / np.maximum(A, 1e-12)) / (n - 2), 1.); x = (t - t.mean()) / 365.25; q, _ = np.linalg.qr(np.column_stack([np.ones(n), x, x * x]) / er[:, None]); d2 = ((q.T @ (v / er)) ** 2).sum(); return dict(n=n, A=A[0] / f[0], B=B[0] / f[0], f=f[0], F=d2 / 2 / max((c0 - d2) / (n - 3), 1e-9)), A / f, B / f
G = np.linspace(0, 3, 301)
def lnl(l, A, B): x = l * B; return np.logaddexp(x, -x) - np.log(2) - .5 * l * l * A
def stack(u): z = np.array([lnl(l, u.A.values, u.B.values).sum() for l in G]); q = np.exp(z - z.max()); q = np.cumsum(q) / q.sum(); return [G[min(np.searchsorted(q, y), 300)] for y in (.5, .025, .975)], z[100]
if __name__ == '__main__':
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 900; T = pd.read_csv(HERE + '/data/orbits.csv.gz', index_col=0); say('published table', len(T))
    g = tap("select source_id, m2_dark from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where gold_sample = 'true'").drop_duplicates('source_id').set_index('source_id'); say('gold sample from the archive', len(g)); O = T[(T.solution_type == 'Orbital') & T.mass_if_dark_mjup.between(13, 80) & (T.seen_before_freeze == 0) & (T.expected_sn > .5)]; pick = lambda u: list(u.index if len(u) <= M else u.sample(M, random_state=3).index)
    S = {'long': pick(O[O.period_d.between(1500, 2000) & (O.significance < 20) & (O.strict == 0)]), 'control': pick(O[O.period_d.between(500, 1000) & (O.significance > 10)]), 'short': pick(T[(T.period_d < 100) & (T.significance < 10) & (T.solution_type == 'OrbitalAlternative') & (T.strict == 0) & T.mass_if_dark_mjup.between(13, 80) & (T.expected_sn > .5)]), 'gold': list(g.index)}; ids = np.unique(np.concatenate([np.array(x) for x in S.values()]))
    o = pd.concat([scan('NssTwoBodyOrbit', ids), scan('NssTwoBodyOrbitSupp', ids)], ignore_index=True); o['order'] = o.solution_type.map({'OrbitalAlternative': 0, 'Orbital': 1, 'OrbitalPoorlyConstrained': 2, 'AstroSpectroSB1': 3}).fillna(4); o = o.sort_values(['source_id', 'order'], kind='stable').drop_duplicates('source_id').set_index('source_id'); say('orbits read again', len(o), 'of', len(ids)); o['K'] = 29.785 * o.semi_major_axis / o.parallax / (o.period / 365.25) * np.sin(np.radians(o.inclination)) / np.sqrt(1 - o.eccentricity ** 2); o['sig'] = o.semi_major_axis / o.semi_major_axis_error
    d = velocities(o.index); d = d[d.rv_validity_flag.astype(bool) & ~d.rv_assumed_sb2.fillna(False).astype(bool) & np.isfinite(d.radial_velocity + d.radial_velocity_error)]; d['t'] = d.obs_time_rv + d.obs_time_bary_corr.fillna(0) / 86400e9 - 2739.375; say('epoch velocities', len(d), 'of', d.source_id.nunique(), 'stars'); R, NA, NB = {}, {}, {}
    for s, x in d.groupby('source_id'):
        y = star(x.radial_velocity.values.astype(float), x.radial_velocity_error.values.astype(float), x.t.values.astype(float), o.loc[s])
        if y: R[s], NA[s], NB[s] = y
    R = pd.DataFrame(R).T; R.index.name = 'source_id'; R = R.join(o[['period', 'sig']]); R['es'] = np.sqrt(R.A)
    def show(lab, idx):
        u = R.loc[R.index.intersection(idx)]; u = u[(u.es > .5) & (u.es < 10) & (u.f < 9)]; q, l1 = stack(u); A, B = np.array([NA[s] for s in u.index]), np.array([NB[s] for s in u.index]); z = lnl(1., A, B).sum(0)[1:].max(); print('%-52s %4d stars: measured / predicted motion %.2f (95%% %.2f to %.2f), ln L(1)/L(0) %.0f, best of %d shifted phases %.0f' % (lab, len(u), *q, l1, NS, z), flush=True); return q, u
    print(); ql, ul = show('Orbital, 13 to 80 M_J, 1500 to 2000 d, sig < 20', S['long']); qc, uc = show('Orbital, 13 to 80 M_J, 500 to 1000 d, sig > 10', S['control']); qs, us = show('loose alternative, 13 to 80 M_J, P < 100 d', S['short'])
    g = g.join(o[['period', 'sig']]); y = g.period.between(330, 400) & (g.sig < 10); m = g.m2_dark.between(13, 80); qy, _ = show('gold, 13 to 80 M_J, 330 to 400 d, sig < 10', g.index[y & m]); qg, _ = show('gold, 13 to 80 M_J, all other', g.index[~y & m]); q4, _ = show('gold, 13 to 40 M_J, 330 to 400 d, sig < 10', g.index[y & g.m2_dark.between(13, 40)]); q5, _ = show('gold, 13 to 40 M_J, all other', g.index[~y & g.m2_dark.between(13, 40)]); show('gold, 80 to 120 M_J', g.index[g.m2_dark > 80]); g = g.join(T.has_standard_and_alternative_orbit); qn, _ = show('gold, 13 to 80 M_J, one year, alternative orbit only', g.index[y & m & (g.has_standard_and_alternative_orbit == 0)]); check('9 one pipeline only', qn[2] < .3, '%.2f' % qn[0]); print()
    from scipy.stats import f as Fd
    still = lambda u: u[(u.es > 3) & (u.n >= 12) & (u.B.abs() / u.A < .5) & (u.B.abs() / u.A < 1 - 3 / u.es)]; dr = lambda u: (Fd.sf(u.F, 2, u.n - 3) < .01).mean(); a, b = still(ul), still(us)
    check('1 long orbits', ql[2] < .5 and ql[0] > .2, 'only %.2f of the predicted motion at 1500 to 2000 d (full sample: 0.32 to 0.35)' % ql[0]); check('2 positive control', qc[1] > .9, '%.2f' % qc[0]); check('3 short loose orbits', qs[2] < .25, '%.2f, no motion' % qs[0]); check('4 gold, one-year orbits', qy[2] < .45, '%.2f (13 to 40 M_J: %.2f)' % (qy[0], q4[0])); check('5 gold, all other', qg[1] > .9 and q5[1] > .75, '%.2f (13 to 40 M_J: %.2f)' % (qg[0], q5[0]))
    check('6 drift', dr(a) > .25 and dr(b) < .06, 'stars without the predicted motion that drift slowly (p < 0.01): %.0f%% of %d long, %.1f%% of %d short' % (100 * dr(a), len(a), 100 * dr(b), len(b))); f = g.m2_dark.between(15, 35); check('7 desert', f.sum() == 115 and (f & y).sum() == 15, '%d gold companions of 15 to 35 M_J, %d of them weak one-year orbits' % (f.sum(), (f & y).sum()))
    p = T[T.mass_if_dark_mjup.between(13, 80) & T.p_moves_as_predicted.notna()]; z = p.solution_type.isin(['Orbital', 'OrbitalPoorlyConstrained']) & p.period_d.between(1500, 2000) & (p.significance < 40); check('8 table', len(p) > 1e5, '%d orbits of 13 to 80 M_J, %.0f%% expected to move as predicted; %d (%.0f%%) lie at 1500 to 2000 d with significance below 40, where %.0f%% do' % (len(p), 100 * p.p_moves_as_predicted.mean(), z.sum(), 100 * z.mean(), 100 * p.p_moves_as_predicted[z].mean()))
    say('ALL PASS' if not bad else 'FAILED: ' + ', '.join(bad)); sys.exit(bool(bad))
