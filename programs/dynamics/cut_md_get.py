"""Goal K, red dwarf hosts: Gaia photometry of hosts with orbits and of quiet red dwarfs, then 2MASS + AllWISE -> data/dynamics/cut/md_hosts.parquet, md_quiet.parquet. Prints totals only."""
import sys, os, time, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = ["programs/dynamics", "."]; import wise; from gdr4.tap import tap
D = "data/dynamics/cut/"; PH = "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ipd_frac_multi_peak, radial_velocity"
def pixel(p, S=2**35 * 4**6):
    for t in range(6):
        try: return tap(f"select source_id, ra, dec, b, parallax, parallax_error, pmra, pmdec, ruwe, {PH} from gaiadr4.gaia_source where source_id between {p * S} and {p * S + S - 1} and parallax>1.8 and parallax_over_error>30 and phot_g_mean_mag<17.3 and ruwe<1.15 and ipd_frac_multi_peak<2", "cut")
        except Exception as e: err = str(e)[-120:]; time.sleep(8)
    print("lost", p, err, flush=True)
def gaia(k):
    if k == "second": d = pd.read_parquet("data/dynamics/third/orbits.parquet").sort_values("significance", ascending=False).drop_duplicates("source_id").merge(pd.read_parquet(D + "md2_gaia.parquet"), on="source_id"); MG = d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10; return d[MG.between(6.1, 11.8) & ~((d.significance <= 15) & (MG < 8.6))].sort_values("source_id").reset_index(drop=True)
    if k == "hosts": d = pd.read_parquet("data/dynamics/third/orbits.parquet").sort_values("significance", ascending=False).drop_duplicates("source_id").merge(pd.read_parquet(D + "md_gaia.parquet"), on="source_id"); d = d[(d.parallax / d.parallax_error > 30) & (d.significance > 15)]
    else:
        px = np.sort(np.random.default_rng(21).choice(12 * 4**6, 700, replace=False))      # 700 random pixels of 0.84 square degrees
        with ThreadPoolExecutor(3) as x: d = pd.concat([z for z in x.map(pixel, px.tolist()) if z is not None and len(z)])
    MG = d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10; return d[MG.between(7.5, 12.5)].drop_duplicates("source_id").sort_values("source_id").reset_index(drop=True)
def phot(d, k, C=1500):
    O = D + "qp_" + k + "/"; os.makedirs(O, exist_ok=True)
    def one(i):
        f = O + f"{i:03d}.parquet"
        if not os.path.exists(f): t = time.time(); wise.both(d.iloc[i * C:(i + 1) * C]).to_parquet(f); print(k, i, round(time.time() - t), "s", flush=True)
    with ThreadPoolExecutor(4) as x: list(x.map(one, range((len(d) - 1) // C + 1)))
    return d.merge(pd.concat([pd.read_parquet(O + f) for f in sorted(os.listdir(O))]), on="source_id", how="left")
for k in sys.argv[1:]:
    f = D + f"md_{k}0.parquet"
    if not os.path.exists(f): d = gaia(k); d.to_parquet(f)
    d = pd.read_parquet(f); print(k, len(d), flush=True)
    if k == "quiet" and len(d) > 24000: d = d.sample(24000, random_state=5).sort_values("source_id").reset_index(drop=True)
    p = phot(d, k); p.to_parquet(D + f"md_{k}.parquet"); print("DONE", k, len(p), p.k_m.notna().sum(), p.w1mpro.notna().sum(), flush=True)
