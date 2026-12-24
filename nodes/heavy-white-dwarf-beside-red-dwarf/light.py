"""Raw epochs, Swift images, catalogue magnitudes and white dwarf models for verify.py. Everything is downloaded."""
import gzip, io, os, tarfile, time, warnings, numpy as np, pandas as pd, requests; from scipy.optimize import least_squares, brentq; from scipy.interpolate import RegularGridInterpolator as RGI
warnings.simplefilter('ignore'); YR = 365.25 * 86400; HOST, WIDE = 312030271703261440, 312030267408341504
POS = np.array([[13.450294909, 29.704850467, 49.480, 1.808], [13.44848, 29.70439, 49.637, .627]])     # Gaia DR4 at 2017.5: ra, dec, proper motion
def web(u, **k):
    for i in range(6):
        try: r = requests.get(u, timeout=120, **k); r.raise_for_status(); return r
        except Exception as e: err = e; time.sleep(4 * 2 ** i)
    raise err
# ------------------------------------------------ orbit
def P(v):
    if isinstance(v, str): v = v.strip('()[] ').split(',')
    return np.array([np.nan if x is None or str(x).strip().lower() in ('nan', 'null', 'none', '') else float(x) for x in v])
def epochs(f, s=HOST):
    """raw epochs from the bulk file of the Gaia archive; only the pages of this star are read. One along-scan position per field transit: weighted mean of the good CCD strips AF2 to AF9."""
    from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http; p = 'datafusion.execution.parquet.'; c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')); c.register_object_store('https://', Http('https://cdn.gea.esac.esa.int'), 'cdn.gea.esac.esa.int')
    for k in range(6):
        try: c.register_parquet('t%d' % k, 'https://cdn.gea.esac.esa.int/Gaia/gdr4/' + f); d = c.sql('select transit_id, obs_time_tcb, obs_time_bary_corr, scan_pos_angle, parallax_factor_al, centroid_pos_al, centroid_pos_error_al, transit_proc_flags, ccd_proc_flags, multipeak, blended from t%d where source_id = %d' % (k, s)).to_pandas(); break
        except Exception as e: err = e; time.sleep(3 * 2 ** k)
    else: raise err
    R = []
    for r in d.itertuples():
        w, e, th, t, fl = (P(getattr(r, c)) for c in ('centroid_pos_al', 'centroid_pos_error_al', 'scan_pos_angle', 'obs_time_tcb', 'ccd_proc_flags')); q = np.where(np.isfinite(fl), fl, 32).astype(int); ok = np.isfinite(w + e + th + t) & (e > 0) & ((q & 1056) == 0) & np.isin(q & 15, (0, 4, 9)); ok[0] = False
        if ok.sum() < 3 or (int(r.transit_proc_flags) >> 15) & 1 or str(r.multipeak).lower() == 'true' or str(r.blended).lower() == 'true' or not np.isfinite(r.obs_time_bary_corr): continue
        m = np.median(w[ok]); ok &= abs(w - m) < 4 * np.maximum(1.4826 * np.median(abs(w[ok] - m)), np.where(e > 0, e, 1))
        if ok.sum() < 3: continue
        g = 1 / e[ok] ** 2; a = np.radians(th[ok]); R.append((((g * t[ok]).sum() / g.sum() + r.obs_time_bary_corr) * 1e-9 / YR - 7.5, np.arctan2((g * np.sin(a)).sum(), (g * np.cos(a)).sum()), (g * w[ok]).sum() / g.sum(), g.sum() ** -.5, r.parallax_factor_al, (int(r.transit_id) >> 15) & 1))
    return pd.DataFrame(R, columns=['t', 'th', 'w', 's', 'fp', 'fov']).sort_values('t').reset_index(drop=True)
def xy(t, P_, e, ph):
    M = np.mod(2 * np.pi * (t * 365.25 / P_ - ph), 2 * np.pi); E = M + e * np.sin(M)
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def design(b, P_, e, ph): s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; x, y = xy(t, P_, e, ph); return np.column_stack([s, c, t * s, t * c, b.fp, x * c, x * s, y * c, y * s, b.fov == 1]).astype(float)
def orbit(b, p0, jitter=0., weight=None):
    """5 astrometric parameters, telescope offset, Kepler orbit"""
    w = np.sqrt(1. if weight is None else weight) / np.hypot(b.s.values, jitter)
    def lin(p): X = design(b, np.exp(p[0]), p[1], p[2]); q = np.linalg.lstsq(X * w[:, None], b.w.values * w, rcond=None)[0]; return q, b.w.values - X @ q
    r = least_squares(lambda p: lin(p)[1] * w, [np.log(p0[0]), p0[1], p0[2]], bounds=([np.log(p0[0]) - .4, 0, p0[2] - 1], [np.log(p0[0]) + .4, .95, p0[2] + 1]), loss='soft_l1', f_scale=3., x_scale=[.01, .05, .05]); q, res = lin(r.x); A, B, F, G = q[5:9]; u, v = (A * A + B * B + F * F + G * G) / 2, A * G - B * F; a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); return dict(P=np.exp(r.x[0]), e=r.x[1], ph=r.x[2], lin=q, a=a, inc=np.degrees(np.arccos(v / a ** 2)), plx=q[4], res=res, A=a / q[4] / (np.exp(r.x[0]) / 365.25) ** (2 / 3))
# ------------------------------------------------ Swift
ZP = dict(uuu=(19.36, 'U'), uw2=(19.11, 'UVW2'))                     # AB zero points of UVOT, Breeveld et al. 2011
def swift():
    from astropy.io import fits; from astropy.wcs import WCS; O = []
    for ob, f in (('00047961/00047961002', 'sw00047961002uuu'), ('00082382/00082382001', 'sw00082382001uw2')):
        def g(x): c = web('https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:SWIFT/url/missions/swift_uvot/%s/%s%s' % (ob, f, x)).content; return fits.open(io.BytesIO(gzip.decompress(c) if x.endswith('gz') else c))
        H, E = g('_sk.img'), g('_ex.img.gz'); zp, nm = ZP[f[-3:]]
        for i in range(1, len(H)):
            h = H[i].header; y = 2000 + (h['TSTART'] / 86400 + 51910 - 51544.5) / 365.25; p = POS.copy(); p[:, 1] += (y - 2017.5) * POS[:, 3] / 3.6e6; p[:, 0] += (y - 2017.5) * POS[:, 2] / 3.6e6 / np.cos(np.radians(p[:, 1])); x, yy = WCS(h).all_world2pix(p[:, 0], p[:, 1], 0); sc = abs(h['CDELT2']) * 3600; n = int(18 / sc); cx, cy = int(x.mean()), int(yy.mean()); cut = np.s_[cy - n:cy + n + 1, cx - n:cx + n + 1]; a, ex = H[i].data[cut].astype(float), E[i].data[cut].astype(float); Y, X = np.mgrid[cut]
            def psf(x0, y0, fw, b=3.5): al = fw / 2 / np.sqrt(2 ** (1 / b) - 1); return (b - 1) / np.pi / al ** 2 * (1 + ((X - x0) ** 2 + (Y - y0) ** 2) / al ** 2) ** -b
            def dev(q): m = np.maximum(ex * (q[0] * psf(x[0] + q[3], yy[0] + q[4], q[5]) + q[1] * psf(x[1] + q[3], yy[1] + q[4], q[5]) + q[2]), 1e-6); return (np.sign(a - m) * np.sqrt(2 * np.maximum(m - a + np.where(a > 0, a * np.log(np.maximum(a, 1e-9) / m), 0), 0))).ravel()
            r = least_squares(dev, [1., 1., 1e-3, 0, 0, 2.6 / sc], bounds=([0, 0, 0, -4 / sc, -4 / sc, 1.8 / sc], [500, 500, 5, 4 / sc, 4 / sc, 4 / sc]), x_scale=[.5, .5, 1e-3, .5, .5, .5]); q = r.x; e = np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)))
            d2 = lambda q: (lambda m: (np.sign(a - m) * np.sqrt(2 * np.maximum(m - a + np.where(a > 0, a * np.log(np.maximum(a, 1e-9) / m), 0), 0))).ravel())(np.maximum(ex * (q[0] * psf(x[0] + q[3], yy[0] + q[4], q[5]) + q[1] * psf(x[1] + q[6], yy[1] + q[7], q[5]) + q[2]), 1e-6)); r2 = least_squares(d2, np.r_[q, q[3:5]], x_scale=[.5, .5, 1e-3, .5, .5, .5, .5, .5]); e2 = np.sqrt(np.diag(np.linalg.inv(r2.jac.T @ r2.jac))) * sc; off = (r2.x[[3, 4]] - r2.x[[6, 7]]) * sc      # places of both stars free: offset of the red dwarf's light from Gaia, measured from the wide star
            O.append(dict(offset=off, offset_error=np.hypot(e2[[3, 4]], e2[[6, 7]]), band=nm, year=y, host=zp - 2.5 * np.log10(q[0]), host_error=1.086 * e[0] / q[0], wide=zp - 2.5 * np.log10(q[1]), wide_error=1.086 * e[1] / q[1], image=a, x=x + q[3] - cx + n, y=yy + q[4] - cy + n, scale=sc))
    return O
# ------------------------------------------------ catalogues
def viz(cat, ra, de, rad, cols):
    t = web('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': cat, '-c': f'{ra:.6f} {de:+.6f}', '-c.rs': rad, '-out': cols}).text; l = [x for x in t.split('\n') if x and x[0] != '#']; return pd.DataFrame([[pd.to_numeric(y.strip(), errors='coerce') for y in x.split('\t')] for x in l[3:]], columns=l[0].split('\t'))
# ------------------------------------------------ white dwarf models of the Montreal group
C = dict(u=24, g=25, G=37, BP=38, RP=39, FUV=40, NUV=41, age=48); TG = np.log10(np.geomspace(5000, 60000, 200))
def grids():
    z = tarfile.open(fileobj=io.BytesIO(web('https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/AllTables.tar.gz').content)); T = {}
    for f in z.getmembers():
        b = os.path.basename(f.name)
        if not b.startswith('Table_Mass_'): continue
        k = -1; R = {0: [], 1: []}
        for l in z.extractfile(f).read().decode().split('\n'):
            if 'grid' in l: k += 1; continue
            try: v = [float(x) for x in l.split()]
            except ValueError: continue
            if len(v) >= 49: R[k].append(v)
        T[float(b.split('_')[-1])] = R
    M = np.array(sorted(m for m in T if m >= .4)); G = {}
    for k in (0, 1):
        G[k] = {}; M_ = [m for m in M if T[m][k]]                   # the 1.334 solar mass table has no helium block
        for b, c in C.items():
            Z = []
            for m in M_: t = np.array(T[m][k]); t = t[np.argsort(t[:, 0])]; Z.append(np.interp(TG, np.log10(t[:, 0]), np.log10(np.maximum(t[:, c], 1)) if b == 'age' else t[:, c]))
            G[k][b] = RGI((M_, TG), np.array(Z), bounds_error=False, fill_value=np.nan)
    return G
def laplata(G):
    """the same grid with the La Plata models above 1.05 solar masses: oxygen and neon core (Camisassa et al. 2019 to 1.23, Althaus et al. 2022 with general relativity from 1.29 to 1.369) and carbon and oxygen core (Camisassa et al. 2022, Althaus et al. 2023 to 1.382)"""
    import zipfile; W = 'https://evolgroup.fcaglp.unlp.edu.ar/public/oldpage/TRACKS/'; A, B = (zipfile.ZipFile(io.BytesIO(web(W + n + '.zip').content)) for n in ('Hrichmodels', 'relativistic')); K = dict(u=8, g=9, G=5, BP=6, RP=7, FUV=26, NUV=27, age=2); O = {}
    def tab(z, f): v = np.array([[float(x) for x in l.split()] for l in z.read(f).decode().split('\n') if l.strip() and l.strip()[0] != '#']); v = v[np.argsort(v[:, 0])]; return lambda c: np.interp(TG, np.log10(v[:, 0]), v[:, c])
    for core, fa, fb in (('ONe', 'Hrich/0.02/%sHrichONe.dat', 'relativistic/ONe/t%s_R.dat'), ('CO', 'Hrich/0.02/%sHrich_0.02.dat', 'relativistic/CO/t%sCO_R.dat')):
        T = [(m, tab(A, fa % n)) for m, n in ((1.10, '110'), (1.16, '116'), (1.23, '123'))] + [(m, tab(B, fb % n)) for m, n in ((1.29, '129'), (1.31, '131'), (1.33, '133'), (1.35, '135'), *(((1.369, '1369'),) if core == 'ONe' else ((1.37, '137'), (1.382, '1382'))))]; uv = tab(A, fa % '129'); ms = np.r_[np.arange(.4, 1.06, .05), [m for m, _ in T]]; O[core] = {}
        for b, c in K.items():
            Y = [G[b](np.column_stack([np.full(len(TG), m), TG])) for m in ms[:-len(T)]]
            for m, t in T: Y.append(np.log10(np.maximum(t(2) * 1e9, 1)) if b == 'age' else t(c) if m < 1.25 or b not in ('FUV', 'NUV') else t(8) + uv(c) - uv(8))      # no ultraviolet columns in the relativistic tables: colour of the 1.29 model
            O[core][b] = RGI((ms, TG), np.array(Y), bounds_error=False, fill_value=np.nan)
    return O
def wd(G, m, l): o = {b: float(f((m, l))) for b, f in G.items()}; o['W2'] = o['FUV'] + (o['NUV'] - o['FUV']) * np.log(2000 / 1528) / np.log(2271 / 1528); o['U'] = o['u']; return o
add = lambda *m: -2.5 * np.log10(sum(10 ** (-.4 * np.array(m)))); KX = dict(u=4.24, U=4.9, W2=8.3, FUV=7.9, NUV=7.6, g=3.30, G=2.4, BP=3.0, RP=1.8)       # extinction per E(B-V)
def pull(m, m1, share): return (m + m1) ** (1 / 3) * (m / (m + m1) - share)     # wobble / parallax / P^(2/3) of a companion that gives a share of the light
