"""Round 13: black holes beside giants of globular clusters from single DR4 speeds. Rules in LOG.md, 12-29 21:1x, fixed before any member was looked at. Epochs: valid, or invalid only through bits 256 and 512.
bhrv.py prep            -> data/clusters/r13/bh_ep.parquet, bh_st.parquet (epochs and stars: members, and halo giants vt > 200 for comparison)
bhrv.py run MODE i n    -> data/clusters/r13/bh_MODE_i.parquet, MODE = shuf (visits shuffled), inj (planted black holes), fld (comparison giants as they are), data (members as they are: only after the forecast is reported)"""
import sys, os, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src")
from numba import njit
R = "data/clusters/r13/"; F0, DF, NF = 1 / 2000, 1 / 9000, 18000
@njit(cache=True, fastmath=True)
def pgram(t, y, w):
    n = len(t); W = w.sum(); ym = (w * y).sum() / W; z = y - ym; c0 = (w * z ** 2).sum(); b = c0; bi = 0; o = np.zeros(3); c = np.cos(2 * np.pi * F0 * t); s = np.sin(2 * np.pi * F0 * t); dc = np.cos(2 * np.pi * DF * t); ds = np.sin(2 * np.pi * DF * t); wz = w * z
    for i in range(NF):
        C = S = CC = CS = YC = YS = 0.
        for j in range(n):
            cj, sj = c[j], s[j]; q = w[j]; C += q * cj; S += q * sj; CC += q * cj * cj; CS += q * cj * sj; YC += wz[j] * cj; YS += wz[j] * sj; c[j] = cj * dc[j] - sj * ds[j]; s[j] = sj * dc[j] + cj * ds[j]
        SS = W - CC - S * S / W; CC -= C * C / W; CS -= C * S / W; D = CC * SS - CS * CS
        if D < 1e-3 * CC * SS + 1e-12: continue
        A = (YC * SS - YS * CS) / D; B = (YS * CC - YC * CS) / D; x = c0 - A * YC - B * YS
        if x < b: b = x; bi = i; o[0] = A; o[1] = B; o[2] = ym - (A * C + B * S) / W
    return c0, b, bi, o
def visits(t, v, e):
    o = np.argsort(t); t, v, e = t[o], v[o], np.hypot(e[o], .3); k = np.abs(v - np.median(v)) < 400; t, v, e = t[k], v[k], e[k]
    if len(t) < 6: return None
    b = np.r_[0, np.cumsum(np.diff(t) > .1)]; w = 1 / e ** 2; W = np.bincount(b, w); return np.bincount(b, w * t) / W, np.bincount(b, w * v) / W, 1 / np.sqrt(W)
def m2min(K, P, M1=.8):
    f = 1.0361e-7 * K ** 3 * P; m = np.maximum(f, .1)
    for _ in range(60): m = (f * (M1 + m) ** 2) ** (1 / 3)
    return m
def test(t, y, e):
    k = np.ones(len(t), bool); w = 1 / e ** 2; q0 = 1.4826 * np.median(np.abs(y - np.median(y))) / np.median(e)
    for it in range(5):
        c0, c, i, o = pgram(t[k], y[k], w[k]); f = F0 + i * DF; r = y - o[2] - o[0] * np.cos(2 * np.pi * f * t) - o[1] * np.sin(2 * np.pi * f * t) if c < .6 * c0 else y - np.median(y[k]); sc = max(1, 1.4826 * np.median(np.abs(r[k] / e[k]))); q = np.abs(r / e) < 5 * sc
        if (q == k).all() or q.sum() < 7: break
        k = q
    n = k.sum(); K = np.hypot(o[0], o[1]); return dict(nv=len(t), n=n, q=q0, T=(n - 5) * np.log(c0 / max(c, 1e-9)), P=1 / f, K=K, s1=c / max(n - 5, 1), me=np.median(e), M=m2min(K, 1 / f))
def rl(q): return .49 * q ** (2 / 3) / (.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3)))
def orbit(t, P, e, M2, si, om, ph, M1=.8):
    M = 2 * np.pi * (t / P + ph) % (2 * np.pi); E = M + e * np.sin(M)
    for _ in range(40): E = E - np.clip((E - e * np.sin(E) - M) / (1 - e * np.cos(E)), -1, 1)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); K = 29.785 * M2 * si / (M1 + M2) ** (2 / 3) / (P / 365.25) ** (1 / 3) / np.sqrt(1 - e * e); return K * (np.cos(nu + om) + e * np.cos(om)), K
def prep():
    import props as Q
    s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp", "mem", "rrh", "sig0", "dv", "vesc", "edv", "zplx", "phot_variable_flag", "phot_variable_best_class", "radial_velocity", "radial_velocity_error", "rv_nb_transits", "drv"]); s = s[s.mem & (s.phot_g_mean_mag < 17.5)].drop_duplicates("source_id").join(Q.harris()[["feh", "ebv"]], on="cluster"); s["fld"] = False; s = Q.fill(s)
    p = pd.read_parquet("data/clusters/props.parquet"); p = p[(p.cluster == "FIELD") & (p.vt > 200) & (p.MG0 > -3) & p.D.between(2.2, 9.5)].drop_duplicates("source_id"); p["fld"] = True; S = pd.concat([s, p[~p.source_id.isin(s.source_id)]]); C = ["source_id", "rv_validity_flag", "rv_invalid_reason", "radial_velocity", "radial_velocity_error", "obs_time_rv", "obs_time_bary_corr", "grvs_mag", "expected_sig_to_noise"]
    E = [pd.read_parquet(f) for f in sorted(glob.glob(R + "ep/*.parquet"))]; E = pd.concat([x[x.member.astype(bool)][C] for x in E if len(x)]); f = pd.read_parquet("data/clusters/rvep.parquet", columns=C); E = pd.concat([E, f[f.source_id.isin(p.source_id) & ~f.source_id.isin(E.source_id)]]); g = E.groupby("source_id"); S["ntr"] = S.source_id.map(g.size()); S["grvs"] = S.source_id.map(g.grvs_mag.median()); S["esn"] = S.source_id.map(g.expected_sig_to_noise.median())
    E = E[E.radial_velocity.notna() & (E.rv_validity_flag.astype(bool) | E.rv_invalid_reason.isin([256, 512, 768])) & (E.radial_velocity_error < 40)]; E["t"] = E.obs_time_rv + E.obs_time_bary_corr / 8.64e13; S["nok"] = S.source_id.map(E.groupby("source_id").size()).fillna(0); E = E[["source_id", "t", "radial_velocity", "radial_velocity_error"]].sort_values(["source_id", "t"]); E.to_parquet(R + "bh_ep.parquet"); S.to_parquet(R + "bh_st.parquet"); return S
def run(mode, i, n, m=1):
    S = pd.read_parquet(R + "bh_st.parquet"); S = S[(S.nok >= 8) & (S.MG0 < 3)]; S = S[S.fld] if mode in ("fld", "fldshuf") else S[~S.fld]; S = S[(S.source_id // 34359738368 * 2654435761 % 4294967296) % n == i].set_index("source_id"); E = pd.read_parquet(R + "bh_ep.parquet"); E = E[E.source_id.isin(S.index)]; O = []; import time; t0 = time.time()
    for sid, x in E.groupby("source_id"):
        t, v, e = x.t.values, x.radial_velocity.values.astype(float), x.radial_velocity_error.values.astype(float); r = np.random.default_rng([int(sid) % 999999893, len(mode)]); z = visits(t, v, e)
        if z is None or len(z[0]) < 8: continue
        if mode in ("fld", "data"): O.append(dict(source_id=sid, **test(*z))); continue
        for _ in range(m):
            if "shuf" in mode: j = r.permutation(len(z[0])); O.append(dict(source_id=sid, **test(z[0], z[1][j], z[2][j]))); continue
            for M2 in (5, 10, 20):
                P = 10 ** r.uniform(0, 3); ee = r.uniform(0, .8) if P > 30 else 0; si = np.sqrt(1 - r.uniform() ** 2); a = 4.2083 * ((.8 + M2) * P ** 2) ** (1 / 3); fit = S.Rs[sid] < a * (1 - ee) * rl(.8 / M2); d, K = orbit(t, P, ee, M2, si, r.uniform(0, 6.2832), r.uniform()); y = visits(t, v + d, e); u = test(*y) if y is not None and len(y[0]) >= 8 else dict(T=0., n=0, nv=0, M=0.)
                O.append(dict(source_id=sid, iM=M2, iP=P, ie=ee, iK=K, fit=fit, **u))
    pd.DataFrame(O).to_parquet(R + f"bh_{mode}_{i}.tmp"); os.replace(R + f"bh_{mode}_{i}.tmp", R + f"bh_{mode}_{i}.parquet"); print(mode, i, len(O), int(time.time() - t0), "s", flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "prep": prep()
    else: run(sys.argv[2], *map(int, sys.argv[3:]))
