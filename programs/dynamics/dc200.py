"""Goal D: dark companions of FGK dwarfs at 100 to 200 pc from DPAC acceleration stars. dc200.py select | fetch NPROC | fit NPROC
Selection: jerk solutions with F = (a/plx)(2 pi a/j)^(4/3)/4 pi^2 > 0.05 (keeps ~90% of injected dark companions above 0.7 Msun at 7 to 30 yr, dcmock200), G < 16, M_G 3 to 8.2."""
import sys, glob, os, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
D = "data/dynamics/vol/"
if __name__ == "__main__":
    k = sys.argv[1]
    if k == "select":
        import pyarrow.parquet as pq, mlr; a = pd.read_parquet(D + "acc200.parquet"); q = pd.concat([pd.read_parquet(f) for f in glob.glob(D + "p200/*.parquet")])
        print("parents", len(q)); a = a.drop(columns=["ruwe", "parallax_error"]).merge(q.drop(columns="parallax"), on="source_id"); a["G"] = a.phot_g_mean_mag; a["MG"] = a.G + 5 * np.log10(a.parallax / 100); a["fgk"] = a.MG.between(3, 8.2); print("all", len(a), "FGK", a.fgk.sum(), "G < 16", (a.fgk & (a.G < 16)).sum()); s = a[a.fgk & (a.G < 16) & (a.F > .05)].copy(); s["M1"] = mlr.mass(s.MG.values); print("selected", len(s)); print(s[["G", "MG", "M1", "parallax", "F"]].describe().round(2).to_string()); s.to_parquet(D + "sel200.parquet")
    else:
        s = pd.read_parquet(D + "sel200b.parquet").sort_values("source_id"); import bhwide as B, volextfit as X; from concurrent.futures import ProcessPoolExecutor; t0 = time.time()
        if k == "fetch": B.C.fetch(s.source_id.values, int(sys.argv[2])); print("fetch done %.0fs" % (time.time() - t0))
        else:
            f = D + "fit200b.parquet"; done = pd.read_parquet(f) if os.path.exists(f) else pd.DataFrame(dict(source_id=[])); s = s[~s.source_id.isin(done.source_id) & [os.path.exists(f"{B.C.RAW}/{i}.parquet") for i in s.source_id]]; print("to fit", len(s), flush=True); R = []
            with ProcessPoolExecutor(int(sys.argv[2])) as ex:
                for i, u in enumerate(ex.map(X.one, [(int(r.source_id), r.G, r.parallax) for r in s.itertuples()], chunksize=16)):
                    R.append(u)
                    if i % 1000 == 999: pd.concat([done, pd.DataFrame(R)]).to_parquet(f); print(i + 1, "%.0fs" % (time.time() - t0), flush=True)
            pd.concat([done, pd.DataFrame(R)]).to_parquet(f); print("fit done", len(R), "%.0fs" % (time.time() - t0))
