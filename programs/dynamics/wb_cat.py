"""Build the wide-binary catalogue. BLIND: velocity statistics of pairs with g_N < 1e-9 m/s^2 are written only to data/dynamics/wb_sealed.parquet.
Outputs: wb_cat.parquet (all pairs, x and psi set to NaN below 1e-9), wb_sealed.parquet (pair id, x, psi), wb_chance.parquet (counts per bin from 6 sky shifts)."""
import glob, os, sys, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wb_pairs as P, mlr
from wbfit import GB, G_SI
from scipy.spatial import cKDTree
KV = 4.740470463; INFL = 1.15


def kin(s, a, b, plx):
    """Relative sky-plane velocity [km/s] of b with respect to a after removing perspective, with both stars at the mean distance."""
    d = 1000 / plx; al, de = np.radians(s.ra.values), np.radians(s.dec.values); r = np.c_[np.cos(de) * np.cos(al), np.cos(de) * np.sin(al), np.sin(de)]; e = np.c_[-np.sin(al), np.cos(al), 0 * al]; n = np.c_[-np.sin(de) * np.cos(al), -np.sin(de) * np.sin(al), np.cos(de)]
    ra, rb = s.radial_velocity.values[a], s.radial_velocity.values[b]; wa, wb = 1 / np.nan_to_num(s.radial_velocity_error.values[a], nan=1e6) ** 2, 1 / np.nan_to_num(s.radial_velocity_error.values[b], nan=1e6) ** 2
    rv = np.where(np.isfinite(ra) | np.isfinite(rb), (np.nan_to_num(ra) * wa + np.nan_to_num(rb) * wb) / (wa + wb), 0.0)
    V = lambda i: KV / plx[:, None] * (s.pmra.values[i, None] * e[i] + s.pmdec.values[i, None] * n[i]) + rv[:, None] * r[i]
    D = V(b) - V(a); m = r[a] + r[b]; m /= np.linalg.norm(m, axis=1)[:, None]; D -= (D * m).sum(1)[:, None] * m; S = r[b] - r[a]; S -= (S * m).sum(1)[:, None] * m; S /= np.linalg.norm(S, axis=1)[:, None]
    par = (D * S).sum(1); per = np.linalg.norm(np.cross(S, D), axis=1); sg = KV / plx * INFL * np.sqrt((s.pmra_error.values[a] ** 2 + s.pmra_error.values[b] ** 2 + s.pmdec_error.values[a] ** 2 + s.pmdec_error.values[b] ** 2) / 2)
    return np.hypot(par, per), np.degrees(np.arctan2(per, np.abs(par))), sg, np.isfinite(ra) | np.isfinite(rb)


def build(s, a, b, sep, plx):
    M1, M2 = s.mass.values[a], s.mass.values[b]; vc = P.GAU * np.sqrt((M1 + M2) / sep); v, psi, sg, hrv = kin(s, a, b, plx)
    return pd.DataFrame(dict(a=a, b=b, s=sep, plx=plx, M1=M1, M2=M2, x=v / vc, psi=psi, sig=sg / vc, vc=vc, hrv=hrv, lg=np.log10(G_SI(M1 + M2, sep))))


if __name__ == "__main__":
    t = time.time(); f, s = P.load(); s["parallax"] = s.parallax - s.tentative_parallax_bias.fillna(0); s["MG"] = s.phot_g_mean_mag + 5 * np.log10(s.parallax / 100); s["col"] = s.phot_bp_mean_mag - s.phot_rp_mean_mag; s["mass"] = mlr.mass(s.MG.clip(1, 16))
    # main-sequence ridge from the sample itself (median M_G per colour bin)
    k = (s.MG > 2.5) & s.col.between(.3, 4.5) & (s.MG > 2.2 * s.col + .3); cb = np.arange(.3, 4.6, .1); md = np.array([np.median(s.MG[k & s.col.between(c, c + .1)]) if (k & s.col.between(c, c + .1)).sum() > 30 else np.nan for c in cb]); g = np.isfinite(md)
    s["dms"] = s.MG - np.interp(s.col, cb[g] + .05, md[g]); s["ms"] = s.dms.between(-.5, .8) & (s.MG > 2.8) & (s.MG < 15)
    a, b, sep, plx = P.pairs(s); c = build(s, a, b, sep, plx); c = c[c.x < 5].reset_index(drop=True); print(len(f), "files", len(s), "stars;", len(c), "pairs with x < 5; %.0fs" % (time.time() - t), flush=True)
    # isolation: no other catalogue star in a loosely bound configuration with either member
    n = np.bincount(np.r_[c.a, c.b], minlength=len(s)); c["iso"] = (n[c.a] == 1) & (n[c.b] == 1)
    ff = sorted(glob.glob("data/dynamics/wb/faint_*.parquet")); c["iso_faint"] = True
    if ff:
        q = pd.concat([d for d in (pd.read_parquet(x) for x in ff) if len(d)]); T = cKDTree(P.unit(q.l.values, q.b.values)); U = P.unit(s.l.values, s.b.values)
        for w in "ab":
            i = c[w].values; near = T.query_ball_point(U[i], np.radians(np.minimum(c.s.values, 20000) * c.plx.values / 3.6e6)); bad = np.zeros(len(c), bool)
            for j, L in enumerate(near):
                if L:
                    z = q.iloc[L]; dv = KV / c.plx.values[j] * np.hypot(z.pmra - s.pmra.values[i[j]], z.pmdec - s.pmdec.values[i[j]]); bad[j] = ((np.abs(z.parallax - c.plx.values[j]) < 4 * np.hypot(z.parallax_error, .05) + .03 * c.plx.values[j]) & (dv < 6)).any()
            c["iso_faint"] &= ~bad
    c["rp3"] = False; rp = sorted(glob.glob("data/dynamics/wb/rpair_*.parquet"))
    if rp:                                            # DPAC resolved pairs: any member paired with something other than its wide companion inside s/3
        r = pd.concat([d for d in (pd.read_parquet(x) for x in rp) if len(d)]); r = pd.concat([r[["source_id", "source_id_secondary", "separation_au"]], r.rename(columns=dict(source_id="source_id_secondary", source_id_secondary="source_id"))[["source_id", "source_id_secondary", "separation_au"]]])
        ia, ib = s.source_id.values[c.a], s.source_id.values[c.b]
        for me, ot in ((ia, ib), (ib, ia)):
            m = pd.DataFrame(dict(source_id=me, ot=ot, s=c.s, i=np.arange(len(c)))).merge(r, on="source_id"); m = m[(m.source_id_secondary != m.ot) & (m.separation_au < m.s * .5)]; c.loc[m.i.unique(), "rp3"] = True
    for w, i in (("1", c.a), ("2", c.b)):
        for col in ("source_id", "phot_g_mean_mag", "MG", "col", "dms", "ms", "ruwe", "astrometry_origin", "astrometric_params", "rv_renormalised_gof", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "unreliable_astrometry", "radial_velocity", "radial_velocity_error", "b", "parallax_error", "pmra_error"): c[(col if col != "b" else "gb") + w] = s[col].values[i]
    c["pid"] = np.arange(len(c)); low = c.lg < -9; c[["pid", "x", "psi"]].to_parquet("data/dynamics/wb_sealed.parquet"); c.loc[low, ["x", "psi"]] = np.nan; c.drop(columns=["a", "b"]).to_parquet("data/dynamics/wb_cat.parquet")
    # chance pairs from shifted skies, with the same cuts and in the same acceleration bins
    cl = (c.ms1 & c.ms2 & c.iso); N = np.histogram(c.lg[cl], GB)[0]; Z = np.zeros((6, len(GB) - 1))
    for j, sh in enumerate((3, -3, 5, -5, 8, -8)):
        o = P.pairs(s, sh); u = build(s.assign(ra=s.ra, dec=s.dec), *o) if len(o[0]) else None
        # velocities of shifted pairs use each star's Galactic-frame proper motion rotated by the shift, approximated by the vector difference in local coordinates
        dv = KV / o[3] * np.hypot(s.pmra.values[o[0]] - s.pmra.values[o[1]], s.pmdec.values[o[0]] - s.pmdec.values[o[1]]); M = s.mass.values[o[0]] + s.mass.values[o[1]]; x = dv / (P.GAU * np.sqrt(M / o[2])); k = (x < 5) & s.ms.values[o[0]] & s.ms.values[o[1]]; Z[j] = np.histogram(np.log10(G_SI(M, o[2]))[k], GB)[0] / 2
    pd.DataFrame(dict(lo=GB[:-1], hi=GB[1:], pairs=N, chance=Z.mean(0), chance_sd=Z.std(0))).to_parquet("data/dynamics/wb_chance.parquet"); print(pd.read_parquet("data/dynamics/wb_chance.parquet").to_string()); print("%.0fs" % (time.time() - t))
