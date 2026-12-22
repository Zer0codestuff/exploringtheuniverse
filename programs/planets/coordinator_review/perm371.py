import sys; sys.path.insert(0, "."); sys.path.insert(0, "programs/planets/coordinator_review")
import numpy as np
from gdr4 import epochs
def run(sid, nper=1500, j=0.0):
    b = epochs.load(sid); b = b[b.s < 1].reset_index(drop=True); N = len(b)
    s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; sg = np.hypot(b.s.values, j)
    A = np.column_stack([s, c, s*t, c*t, b.fw.values, (b.fov == b.fov.max())*1.])/sg[:, None]; w = b.w.values/sg
    Q0, _ = np.linalg.qr(A); r = w - Q0@(Q0.T@w)
    P = np.exp(np.linspace(np.log(20), np.log(6000), 1500)); Qs = []
    for p in P:
        f = 2*np.pi*t*365.25/p; B = np.column_stack([s*np.cos(f), s*np.sin(f), c*np.cos(f), c*np.sin(f)])/sg[:, None]
        B -= Q0@(Q0.T@B); Qs.append(np.linalg.qr(B)[0])
    Q = np.stack(Qs)                                            # period, transit, 4
    frac = lambda R: ((np.einsum("pnk,mn->pmk", Q, R)**2).sum(2).max(0))/(R**2).sum(1)
    day = np.unique(np.floor(t*365.25/2), return_inverse=True)[1]; nv = day.max()+1
    rng = np.random.default_rng(3); obs = frac(r[None])[0]
    def null(kind):
        out = []
        for _ in range(nper//100):
            R = []
            for _ in range(100):
                if kind == "transit": q = rng.permutation(r)
                elif kind == "gauss": q = rng.normal(size=N)
                else: q = r*rng.choice([-1, 1], nv)[day]      # sign flip per visit keeps error sizes and correlations
                R.append(q - Q0@(Q0.T@q))
            out.append(frac(np.array(R)))
        return np.concatenate(out)
    print(sid, f"N={N} visits={nv} observed fraction {obs:.3f}")
    for k in ("transit", "visit-sign", "gauss"):
        z = null(k); print(f"   {k:10s} median {np.median(z):.3f} 99% {np.quantile(z,.99):.3f} max {z.max():.3f}  p={(z>=obs).mean():.4f}", flush=True)
for s, j in ((3847128380281953664, 0.), (2910909931633597312, .03), (1071195187567668480, .03)): run(s, j=j)
