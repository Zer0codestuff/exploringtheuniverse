"""Forecast for the published long events, made BEFORE any theta_E of the list is fitted here (the theta_E columns of the DR4 table are not read).
pubforecast.py ids     source ids of published long events outside the DR4 list; extra OGLE events of Golovich et al. with source I < 18
pubforecast.py table   -> data/lensing/long/pub/published_piE.csv: one row per event and published solution; best.csv: one adopted piE distribution per event (joint ground and space fit > Golovich chains > DR4 level 2)
pubforecast.py run     -> forecast.csv: theta_E error from scan times, angles, errors and brightness; theta_E and mass expected from the frozen Galactic model (galmodel seed 1) given tE and |piE|"""
import os, sys, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
import pubpie as P; D = P.D; g = np.random.default_rng(5); K = 8.144
def ids():
    from gdr4 import tap; T = pd.read_parquet(D + "/list.parquet"); o = pd.read_csv(D + "/papers.csv"); d, i = P.near(o.ra, o.dec, T.ra, T.dec); o["source_id"] = np.where(d < 2.5, T.source_id.values[i], o.source_id)
    a = pd.read_parquet(D + "/mroz19.parquet"); d, _ = P.near(a.ra, a.dec, T.ra, T.dec); a = a[(a.teo > 60) & a.t0o.between(2014.6, 2019.9) & (d > 2) & (a.Is < 18)]
    m = pd.concat([o[(o.source_id == 0) & (o.tE > 60)].drop_duplicates("name")[["name", "ra", "dec"]], a.rename(columns={"Name": "name"})[["name", "ra", "dec"]]]); S = []
    for r in m.itertuples():
        q = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,DISTANCE(POINT({r.ra:.6f},{r.dec:.6f}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({r.ra:.6f},{r.dec:.6f},0.00042))")
        if len(q): b = q.sort_values("gm" if "Gaia" in r.name or "ZTF" in r.name else "sep").iloc[0]; S.append(dict(name=r.name, source_id=int(b.source_id), ra=b.ra, dec=b.dec, gm=b.gm, sep=b.sep))
        else: print("no Gaia source:", r.name)
    s = pd.DataFrame(S); s.to_csv(D + "/extra_ids.csv", index=False); print(s.round(2).to_string()); o.loc[o.source_id == 0, "source_id"] = o[o.source_id == 0].name.map(s.set_index("name").source_id).fillna(0).astype("int64"); o.to_csv(D + "/papers_id.csv", index=False)
def piq(x): return dict(zip(("piE", "piE_lo", "piE_hi"), np.quantile(x, [.5, .16, .84])))
def table():
    T = pd.read_parquet(D + "/list.parquet"); o = pd.read_csv(D + "/papers_id.csv"); C = pd.read_parquet(D + "/chains.parquet"); x = pd.read_csv(D + "/extra_ids.csv"); a = pd.read_parquet(D + "/mroz19.parquet").set_index("Name"); o = o[o.source_id > 0]; Q, B = [], []; name = {n: s for n, s in zip(T.ogle, T.source_id) if n}; name.update(dict(zip(x.name, x.source_id)))
    for r in o.itertuples(): Q.append(dict(source_id=r.source_id, name=r.name, ref=r.ref, sol=r.sol, tE=r.tE, tE_e=r.tE_e, pN=r.pN, pN_e=r.pN_e, pE=r.pE, pE_e=r.pE_e, chi2=r.chi2, **piq(np.hypot(g.normal(r.pN, r.pN_e, 4000), g.normal(r.pE, r.pE_e, 4000)))))
    cn = [c for c in C.columns if c != "name"]; print("chain columns", cn); pn, pe, te, u = [next(c for c in cn if c.lower().replace("_", "") in k) for k in (("pien", "pin"), ("piee", "pie"), ("te",), ("u0",))]
    for n, c in C.groupby("name"):
        for sg, z in c.groupby(np.sign(c[u])): 
            if len(z) > .03 * len(c): Q.append(dict(source_id=name[n], name=n, ref="Golovich 2022", sol="+" if sg > 0 else "-", tE=z[te].median(), tE_e=z[te].std(), pN=z[pn].median(), pN_e=z[pn].std(), pE=z[pe].median(), pE_e=z[pe].std(), chi2=np.nan, **piq(np.hypot(z[pn], z[pe]))))
    for r in T.itertuples(): Q.append(dict(source_id=r.source_id, name="", ref="DR4 level 2", sol="", tE=r.paczynski2_te, tE_e=r.paczynski2_te_error, pN=r.paczynski2_parallax_north, pN_e=r.paczynski2_parallax_north_error, pE=r.paczynski2_parallax_east, pE_e=r.paczynski2_parallax_east_error, chi2=r.paczynski2_chi2, **piq(np.hypot(g.normal(r.paczynski2_parallax_north, abs(r.paczynski2_parallax_north_error), 4000), g.normal(r.paczynski2_parallax_east, abs(r.paczynski2_parallax_east_error), 4000)))))
    q = pd.DataFrame(Q); q["rank"] = q.ref.map({"Golovich 2022": 2, "DR4 level 2": 3}).fillna(1); q.loc[q.ref == "2407.13740", "rank"] = 0; q.loc[q.ref.isin(["2309.03324", "2403.09006", "2111.08337"]), "rank"] = 0; q = q.sort_values(["source_id", "rank"]); q.to_csv(D + "/published_piE.csv", index=False)
    G = {**dict(zip(T.source_id, T.gm)), **dict(zip(x.source_id, x.gm))}; RD = {**{s: (r, d) for s, r, d in zip(T.source_id, T.ra, T.dec)}, **{s: (r, d) for s, r, d in zip(x.source_id, x.ra, x.dec)}}; t0 = {**dict(zip(T.source_id, T.t0)), **{s: a.t0o[n] for n, s in zip(x.name, x.source_id) if n in a.index}}; u0 = dict(zip(T.source_id, T.paczynski0_u0.abs()))
    for s, z in q.groupby("source_id"):
        z = z[z["rank"] == z["rank"].min()]; r0 = z.ref.iloc[0]; z = z[z.ref == r0]; z = z[(z.chi2.isna()) | (z.chi2 < z.chi2.min() + 50)]; pp = np.concatenate([np.hypot(g.normal(a_, abs(b_), 4000), g.normal(c_, abs(d_), 4000)) for a_, b_, c_, d_ in zip(z.pN, z.pN_e, z.pE, z.pE_e)]) if r0 != "Golovich 2022" else np.concatenate([np.hypot(C[C.name == n][pn], C[C.name == n][pe]) for n in z.name.unique()])
        B.append(dict(source_id=s, name=z.name.iloc[0], ref=r0, nsol=len(z), ra=RD[s][0], dec=RD[s][1], gm=G[s], t0=t0.get(s, np.nan), u0=u0.get(s, np.nan), tE=z.tE.mean(), piE=np.median(pp), piE_lo=np.quantile(pp, .16), piE_hi=np.quantile(pp, .84), in_dr4=s in set(T.source_id)))
    b = pd.DataFrame(B); b.to_csv(D + "/best.csv", index=False); print(len(b), "events;", b.ref.value_counts().to_dict()); return b
if __name__ == "__main__": {"ids": ids, "table": table}.get(sys.argv[1], lambda: __import__("pubforecast_run").run())()
