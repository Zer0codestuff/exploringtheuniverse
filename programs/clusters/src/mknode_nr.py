"""Tables and figure of nodes/nitrogen-rich-giants-two-origins"""
import sys, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/dr19f.py").read())
O = "nodes/nitrogen-rich-giants-two-origins/"; R = []
for t, s in (("first", a), ("new", b)):
    s = s[(s.cef == 0) & s.Ce.notna()]; q = pd.DataFrame(dict(source_id=s.index, sample=t, n_rich=s.rich.astype(int).values, G=s.g_.round(2).values, dist_kpc=s.D.round(3).values, feh=s.feh_.round(2).values, n_fe=s.dr3.map(sel.N).round(2).values, c_fe=s.dr3.map(sel.C).round(2).values, ce_fe=s.Ce.round(3).values, al_fe=s.Al.round(2).values, vphi=s.vphi.round(0).values, teff=s.teff_.round(0).values, logg=s.logg_.round(2).values, det=s.k.values, false=s.b.values, exposure=s.e.round(3).values, period_yr=np.where(s.k == 1, s.P.round(2), np.nan), amplitude=np.where(s.k == 1, s.A.round(2), np.nan))); R.append(q)
T = pd.concat(R); T.to_csv(O + "stars.csv.gz", index=False); import subprocess; [subprocess.run([sys.executable, "-W", "ignore", "programs/clusters/src/" + x, *y], check=True, stdout=subprocess.DEVNULL) for x, y in (("dr19g.py", []), ("dr19rv.py", ["forecast"]))] if len(sys.argv) > 1 else 0
v = pd.read_parquet("data/clusters/dr19/nodestars_rv.parquet").merge(pd.read_parquet("data/clusters/dr19/rv_dr4.parquet"), on="source_id").set_index("source_id"); v["base"] = v.max_mjd - v.min_mjd
for n, k, j in (("sdss_visits", "n_good_rvs", 0), ("sdss_span_d", "base", 0), ("sdss_scatter", "std_v_rad", 3), ("rvs_transits", "rv_nb_transits", 0), ("rvs_gof", "rv_renormalised_gof", 2)): T[n] = T.source_id.map(v[k]).round(j)
T["ruwe"] = T.source_id.map(v["ruwe"]).round(3)
import dr19rv2 as V; c1 = V.N[V.N.cluster.astype(str).str.upper() != "FIELD"]; c1 = c1[(c1.rrh > 1.5) & ~(c1.c0 < .95)]; k2 = pd.read_parquet("data/clusters/dr19/clusrv.parquet"); k2 = k2[(k2.n_good_rvs >= 2) & (k2.std_v_rad >= 0) & (k2.teff < 5300)]
pd.concat([pd.DataFrame(dict(survey="rvs", source_id=c1.source_id, G=c1.G, dist_kpc=c1.dist_kpc, feh=c1.feh, rvs_transits=c1.rv_nb_transits, rvs_gof=c1.rv_renormalised_gof.round(2))), pd.DataFrame(dict(survey="sdss", source_id=k2.gaia_dr3_source_id, feh=k2.fe_h.round(3), logg=k2.logg.round(2), sdss_visits=k2.n_good_rvs, sdss_span_d=(k2.max_mjd - k2.min_mjd).round(0), sdss_scatter=k2.std_v_rad.round(3)))]).to_csv(O + "cluster_velocities.csv.gz", index=False)
T.to_csv(O + "stars.csv.gz", index=False); print(T.groupby(["sample", "n_rich"]).agg(n=("det", "size"), k=("det", "sum")))
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/dr19e.py").read())
f[["gaia_dr3_source_id", "fe_h", "logg", "N", "C", "Ce", "Al", "vphi", "NR"]].round(3).assign(NR=f.NR.astype(int)).to_csv(O + "field_giants.csv.gz", index=False); kn = k.reset_index(); kn["cluster"] = [c.name.values[int(i)] if "name" in c else i for i in kn.gc]; kn[["cluster", "n", "nr", "feh"]].round(2).to_csv(O + "cluster_giants.csv", index=False); print(kn)
