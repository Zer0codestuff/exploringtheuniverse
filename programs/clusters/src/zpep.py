"""Round 5 side goal (a) and (c): covariance of a0 and parallax from the real scans of 200 giants, for every period; bias of a0 and parallax from full refits; narrow period bins. zpep.py"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import store, hyacc as A, zpper4 as P4, zpper as Z
g = P4.g; q = g.sample(200, random_state=4).reset_index(drop=True); PG = np.array([.2, .3, .4, .5, .6, .7, .8, .9, .95, 1, 1.05, 1.1, 1.2, 1.5, 2, 3, 4]); rng = np.random.default_rng(1)
def kep(t, P, e, T):
    m = 2 * np.pi * (t - T) / P; E = m + e * np.sin(m)
    for _ in range(40): E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def model(p, t, s, c, fw): X, Y = kep(t, np.exp(p[9]), np.clip(p[10], 0, .95), p[11]); return (p[0] + p[2] * t) * s + (p[1] + p[3] * t) * c + p[4] * fw + (p[5] * X + p[7] * Y) * c + (p[6] * X + p[8] * Y) * s
def jac(p, t, s, c, fw):
    X, Y = kep(t, np.exp(p[9]), p[10], p[11]); J = np.c_[s, c, s * t, c * t, fw, X * c, X * s, Y * c, Y * s, np.zeros((len(t), 3))]
    for k, h in ((9, 1e-5), (10, 1e-5), (11, 1e-5)): u, v = p.copy(), p.copy(); u[k] += h; v[k] -= h; J[:, k] = (model(u, t, s, c, fw) - model(v, t, s, c, fw)) / 2 / h
    return J
def size(p): a, b, f, h = p[5:9]; u = (a * a + b * b + f * f + h * h) / 2; v = a * h - b * f; return np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))
if __name__ == "__main__":
    R = []
    for f, x in q.groupby("file"):
        d, _ = store.load(f)
        for z in x.itertuples():
            t, th, fw, w, se = A.epochs(d, int(z.row))
            if len(t) < 30: continue
            s, c = np.sin(th), np.cos(th); vis = np.cumsum(np.r_[0, np.diff(t) > .3 / 365.25])
            for P in PG:
                e, inc, om, Om = .25, np.arccos(rng.uniform(.0, .95)), *rng.uniform(0, 2 * np.pi, 2); a0 = .25 * P ** (2 / 3) * z.parallax * 1.2; TI = a0 * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(inc), np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(inc), -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(inc), -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(inc)]); p = np.r_[0, 0, 0, 0, z.parallax, TI, np.log(P), e, rng.uniform(0, P)]; sg = np.full(len(t), .11)
                pr = np.zeros(12); pr[9] = 1 / .003; pr[10] = 1 / .02; pr[11] = 1 / (.02 * P)      # the velocities hold period, eccentricity and phase
                J = jac(p, t, s, c, fw) / sg[:, None]; C = np.linalg.inv(J.T @ J + np.diag(pr ** 2)); ga = np.zeros(12)
                for k in range(5, 9): u, v = p.copy(), p.copy(); u[k] += 1e-5; v[k] -= 1e-5; ga[k] = (size(u) - size(v)) / 2e-5
                va = ga @ C @ ga; rho = (ga @ C)[4] / np.sqrt(va * C[4, 4]); o = dict(P=P, rho=rho, ea=np.sqrt(va), ep=np.sqrt(C[4, 4]), a0=a0, plx=z.parallax)
                for nm, wn, vn in (("white", .11, 0.), ("visit", .06, .09)):
                    B = []
                    for _ in range(6):
                        y = model(p, t, s, c, fw) + wn * rng.normal(size=len(t)) + vn * rng.normal(size=vis[-1] + 1)[vis]; r = p.copy(); r0 = p + np.where(pr > 0, rng.normal(size=12) / np.maximum(pr, 1e-9), 0)
                        for _ in range(5): J = jac(r, t, s, c, fw) / sg[:, None]; r = r + np.linalg.solve(J.T @ J + np.diag(pr ** 2), J.T @ ((y - model(r, t, s, c, fw)) / sg) + pr ** 2 * (r0 - r)); r[10] = np.clip(r[10], 0, .9)
                        B.append((np.log(size(r) / a0), r[4] - z.parallax))
                    B = np.array(B); o.update({f"da_{nm}": np.median(B[:, 0]), f"dp_{nm}": np.median(B[:, 1])})
                R.append(o)
    R = pd.DataFrame(R); R.to_parquet("data/clusters/r5/zpep.parquet"); R["Zcov"] = 0.; print("stars", len(R) // len(PG)); rows = []
    for P, x in R.groupby("P"):
        m = lambda y: (np.average(y.clip(*np.percentile(y, [2, 98]))), y.clip(*np.percentile(y, [2, 98])).std() / len(y) ** .5); rows.append((P, x.rho.mean(), x.rho.std(), 1000 * x.ep.median(), (x.ea / x.a0).median(), *[k for n in ("white", "visit") for k in (1000 * m(x[f"da_{n}"])[0], 1000 * m(x[f"da_{n}"])[1], 1000 * m(x[f"dp_{n}"])[0], 1000 * m(x[f"dp_{n}"])[1])]))
    print(pd.DataFrame(rows, columns="P rho rho_scatter plx_err_uas ea/a0 | dlna_e3 err dplx_uas err_ v_dlna_e3 v_err v_dplx_uas v_err_".replace("| ", "").split()).round(2).to_string())
    b = np.exp(np.linspace(np.log(.12), np.log(6), 90)); r = np.array([(np.sqrt(u * v), *Z.fixed(g[g.yr.between(u, v)], .0007, .9)[:2], g.yr.between(u, v).sum()) for u, v in zip(b[:-1], b[1:]) if g.yr.between(u, v).sum() > 25]); sm = np.array([np.average(r[:, 1], weights=np.exp(-.5 * (np.log(r[:, 0] / x) / .25) ** 2) / r[:, 2] ** 2) for x in r[:, 0]]); k = (r[:, 1] - sm) / r[:, 2]; print("narrow bins", len(k), "chi2 against a smooth curve", round((k ** 2).sum(), 1), "largest:", [(round(r[j, 0] * 365.25), round(r[j, 1], 1), round(r[j, 2], 1), round(k[j], 1)) for j in np.argsort(-abs(k))[:5]]); al = np.array([63., 63 / 2, 365.25, 182.6, 121.7, 1 / (1 / 63 - 1 / 365.25), 1 / (1 / 63 + 1 / 365.25), 1 / (1 / 63 - 2 / 365.25)])
    for x in al:
        n = g[abs(np.log(g.period / x)) < .04]
        if len(n) > 20: y = Z.fixed(n, .0007, .9); print(f"alias {x:.0f} d: n {len(n)} Z {y[0]:.1f} +- {y[1]:.1f}")
