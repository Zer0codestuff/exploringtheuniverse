"""Gl 710: perihelion with and without an unseen companion."""
import sys, os, numpy as np; sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import flyby as Y; from gdr4.tap import tap_async
S = 4270814637616488064
def cfg():
    h = tap_async("select ra*1000000 as r6, dec*1000000 as d6, e_ra_rad, e_de_rad from public.hipparcos_newreduction where hip=89825", poll=2, verbose=False).iloc[0]
    g = tap_async(f"select ra, dec, ra*1000000 as r6, dec*1000000 as d6, tentative_parallax_bias as zp, phot_g_mean_mag as g, radial_velocity as rv, radial_velocity_error as erv from gaiadr4.gaia_source where source_id={S}", poll=2, verbose=False).iloc[0]
    hip = (1991.25 - 2017.5, (h.r6 - g.r6) * 3.6 * np.cos(np.radians(g.dec)), (h.d6 - g.d6) * 3.6, np.hypot(h.e_ra_rad, .7), np.hypot(h.e_de_rad, .7)); return dict(sid=S, ra=g.ra, dec=g.dec, G=g.g, zp=-g.zp, rv=g.rv, erv=g.erv), hip
if __name__ == "__main__":
    k, hip = cfg(); print("Hipparcos offset [mas] at 1991.25: %.1f %.1f +- %.1f %.1f -> mean motion %.3f %.3f +- %.3f %.3f mas/yr" % (*hip[1:], hip[1] / hip[0], hip[2] / hip[0], hip[3] / -hip[0], hip[4] / -hip[0]))
    P = lambda d: " ".join("P(<%g)=%.3f" % (x, np.mean(d < x)) for x in (.06, .1, .2, .5)); rng = np.random.default_rng(5); out = []
    for nm, kw in (("Gaia epochs only", {}), ("Gaia + Hipparcos", dict(hip=hip)), ("same, wide period prior", dict(hip=hip, prior=(5.6, 1.7))), ("same, log-uniform period", dict(hip=hip, prior=(5, 50))), ("same, stars only (q > 0.12)", dict(hip=hip, qmin=.12))):
        print(nm); o = Y.run(**k, n=1_500_000, **kw); seen = (o["m2"] > .075) & (o["rho"] > 3) & (rng.random(len(o["d"])) < .9); d, ds, sv = o["d"], o["ds"], ~seen; al = o["bf"] * sv.mean()
        print("   all companions the astrometry allows: %s; not seen by Gaia: %.3f of them -> %.4f of the prior; those: %s | P 5%% %.0f yr, median mass %.3f, sep median %.1f arcsec" % (P(d), sv.mean(), al, P(d[sv]), np.percentile(o["P"][sv], 5), np.median(o["m2"][sv]), np.median(o["rho"][sv])))
        for f in (.35, 1.):
            w = f * al / (f * al + (1 - f)) if f < 1 else 1.; mix = np.where(rng.random(20000) < w, rng.choice(d[sv], 20000), rng.choice(ds, 20000)); print("   companion prior %.2f: posterior %.3f; d %.3f [%.3f, %.3f] pc; %s" % (f, w, *np.percentile(mix, [50, 5, 95]), P(mix))); out.append(dict(case=nm, prior=f, post=w, **{"P%g" % x: np.mean(mix < x) for x in (.06, .1, .2, .5)}))
        np.savez("data/dynamics/gl710_%d.npz" % len(out), **{a: o[a] for a in ("d", "P", "q", "a", "ds", "rho", "m2")}, seen=seen, bf=o["bf"])
    import pandas as pd; pd.DataFrame(out).to_csv("data/dynamics/gl710.csv", index=False)
