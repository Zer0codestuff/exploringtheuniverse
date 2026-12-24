"""End-to-end efficiency: a second point is put into the real windows of ordinary quasars; does it pass the table amplitude (own copy of the column, > 0.5) and the image fit rules?
usage: paireff.py <injections per quasar> [processes] -> data/lensing/qso/paireff.csv (one row per injection; separation 40 to 460 mas uniform, share 0.1 to 0.5 uniform)"""
import sys; A = sys.argv[1:]; sys.path[:0] = [".", "programs/lensing"]; import os, numpy as np, pandas as pd, multiprocessing as mp; sys.argv = ["x", "none"]
import qsoimg as Q, qsoinj as I; D = "data/lensing/qso/"
def job(a):
    s, G, n = a; T = np.load(D + "lsf.npz")["T"]; d = Q.read(s); rg = np.random.default_rng(s % 2 ** 31 + 7); O = []
    if not d: return O
    q = Q.Src(d, T)
    for _ in range(n):
        r, f, pa = rg.uniform(40, 460), rg.uniform(.1, .5), rg.uniform(0, 2 * np.pi)
        try: z = Q.Src(I.inject(d, q, r, f, pa, rg), T); am = I.amp(z)[0]; m = z.fit(z.th) if am > .45 else {}
        except Exception as e: print(s, repr(e)[:120], flush=True); continue
        O.append(dict(source_id=s, G=G, D=r, f=f, pa0=np.degrees(pa), amp=am, **{("fit_" + k if k in ("f",) else k): v for k, v in m.items()}))
    return O
if __name__ == "__main__":
    S = pd.read_parquet(D + "S.parquet").set_index("source_id"); L = pd.concat([pd.read_csv(D + f) for f in os.environ.get("LISTS", "list1.csv,list2.csv").split(",")]).drop_duplicates("source_id"); L = L[(L.kind == "c") & np.array([I.ex(s) for s in L.source_id])]; J = [(int(s), S.G[s], int(A[0])) for s in L.source_id if s in S.index]; print(len(J), "ordinary quasars; G", np.percentile([j[1] for j in J], [5, 25, 50, 75, 95]).round(2), flush=True)
    R = []
    with mp.Pool(int(A[1]) if len(A) > 1 else 2) as p:
        for k, o in enumerate(p.imap_unordered(job, J)):
            R += o
            if k % 10 == 9: pd.DataFrame(R).to_csv(D + os.environ.get("OUT", "paireff.csv"), index=False); print(k + 1, len(R), flush=True)
    pd.DataFrame(R).to_csv(D + os.environ.get("OUT", "paireff.csv"), index=False); print("done", len(R))
