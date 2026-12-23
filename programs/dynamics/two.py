"""Two more possible heavy companions at 100 to 200 pc whose pull the astrometry alone leaves open (A_min/A < 0.8): joint fits with DR4 epoch velocities. two.py [id host_mass ...]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import joint as J; from gdr4 import epochs as E
D = "data/dynamics/vol/"; a = sys.argv[1:]; S = {int(a[i]): float(a[i + 1]) for i in range(0, len(a), 2)} or {535026004508019200: 1.08, 4329332948541070976: .97}
if __name__ == "__main__":
    rv = E.fetch(list(S), "EPOCH_PARAMETERS_RVS_SINGLE"); f = pd.concat([pd.read_parquet(D + x)[["source_id", "plxo"]] for x in ("final200.parquet", "fitacc.parquet", "../hw/final.parquet") if __import__("os").path.exists(D + x)]).drop_duplicates("source_id").set_index("source_id")
    for s, M in S.items():
        d = rv.get(s); v = J.rvget(d) if d is not None and len(d) else tuple(np.empty(0) for _ in range(3)); print(s, "velocities", len(v[0]), "" if not len(v[0]) else np.round([v[0] + 2017.5, v[1], v[2]], 2).T.tolist(), flush=True)
        o, h = J.fit(s, f.plxo[s], M, v, H_=J.NOH, nstart=8, ns=3000); np.save(D + f"three_{s}_2.npy", h); m = np.array([J.m2dark(x, M) for x in (h[:, 3] / h[:, 11] / np.exp(h[:, 0])**(2 / 3))[::7]])
        print(s, "| P %.2f (%.2f-%.2f) e %.3f (%.3f-%.3f) K %.1f (%.1f-%.1f) A %.3f f %.2f (%.2f-%.2f) dlnL dark %.1f | M2 dark %.2f (%.2f-%.2f), light free %.2f (%.2f-%.2f)" % (*[o[x] for x in ("P", "P_lo", "P_hi", "e", "e_lo", "e_hi", "K", "K_lo", "K_hi", "A", "f", "f_lo", "f_hi", "dlnl_dark")], *np.percentile(m, [50, 2.5, 97.5]), o["m2"], o["m2_lo"], o["m2_hi"]), "share dark mass > 1.38: %.2f" % (m > 1.38).mean(), flush=True)
