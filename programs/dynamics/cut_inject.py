"""Goal K, selection: a dark companion of 0.40 and one of 0.60 put on the same orbit into the raw epochs of quiet red dwarfs of the host sample's brightness and distance. Which would DR4 publish? Significance from an orbit fit, ruwe from the single star fit."""
import cut_md as C, sys; from cut_md import *; import multiprocessing as mp
sys.path.insert(0, "programs/allsky")
D_ = D
def fits(t, S, Co, pf, w, sg, P, e, ph):
    X = np.c_[S, S * t, Co, Co * t, pf]; W = 1 / sg; Q, _ = np.linalg.qr(X * W[:, None]); y = w * W; r0 = y - Q @ (Q.T @ y); M = 2 * np.pi * (t / P - ph); E = M.copy()
    for _ in range(40): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, z = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); Z = np.c_[Co * x, S * x, Co * z, S * z] * W[:, None]; Z = Z - Q @ (Q.T @ Z); N = Z.T @ Z; p = np.linalg.solve(N, Z.T @ r0); return r0 @ r0, p, np.linalg.inv(N)
def camp(p): A_, B_, F_, G_ = p; u = (p * p).sum() / 2; v = A_ * G_ - B_ * F_; return np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))
def work(a):
    nm, rows = a; import store; d, s = store.load(nm); g = np.random.default_rng(abs(hash(nm)) % 2**32); R = []; idx = {k: i for i, k in enumerate(s.source_id.values)}
    for sid, m1, plx0 in rows:
        if sid not in idx: continue
        i = idx[sid]; q = slice(d["o"][i], d["o"][i + 1]); t, th, w, sg, pf = (d[c][q] for c in ("t", "th", "w", "s", "fw")); S, Co = np.sin(th), np.cos(th); sg = np.hypot(sg, .03)
        if len(t) < 40: continue
        r = np.linalg.lstsq(np.c_[S, S * t, Co, Co * t, pf] / sg[:, None], w / sg, rcond=None)[0]; res = w - np.c_[S, S * t, Co, Co * t, pf] @ r; k = np.abs(res) < 5 * 1.4826 * np.median(np.abs(res)); t, S, Co, pf, w, sg = (x[k] for x in (t, S, Co, pf, w, sg)); base = np.sqrt(np.mean((res[k] / sg)**2))
        for rep in range(3):
            P = np.exp(g.uniform(np.log(.3), np.log(5.5))); e = .1 * g.random(); ph = g.random(); ci = g.uniform(-1, 1); om, Om = g.uniform(0, 2 * np.pi, 2); plx = plx0 * g.uniform(.4, 1.); M = 2 * np.pi * (t / P - ph); E = M.copy()
            for _ in range(40): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
            x, z = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); c, s_, C_, S_ = np.cos(om), np.sin(om), np.cos(Om), np.sin(Om); T = np.array([c * C_ - s_ * S_ * ci, c * S_ + s_ * C_ * ci, -s_ * C_ - c * S_ * ci, -s_ * S_ + c * C_ * ci]); shape = Co * (T[0] * x + T[2] * z) + S * (T[1] * x + T[3] * z); row = [sid, m1, plx, P, ci]
            for m in (.33, .40, .60): a = A(m, m1) * P**(2 / 3) * plx; c0, p, V = fits(t, S, Co, pf, w + a * shape, sg, P, e, ph); ah = camp(p); gr = np.array([(camp(p + 1e-4 * u) - ah) / 1e-4 for u in np.eye(4)]); row += [np.sqrt(c0 / (len(t) - 5)) / base, ah / np.sqrt(gr @ V @ gr) / max(base, 1), ah / a]
            R.append(row)
    return R
if __name__ == "__main__":
    q = pd.read_parquet(D + "md_quiet.parquet"); m, e = F.clean(q.assign(azero_gspphot=0.)); q["m1"] = mann(m[:, 5] + 5 * np.log10(q.parallax) - 10); q = q[(q.phot_g_mean_mag < 16) & q.m1.between(.3, .48)]; ix = pd.read_parquet("data/dynamics/store_index.parquet", columns=["source_id", "f"]); fs = open("data/dynamics/store_files.txt").read().split(); q = q.merge(ix, on="source_id"); print("quiet red dwarfs", len(q), flush=True)
    J = [(fs[f], list(zip(x.source_id, x.m1, x.parallax))) for f, x in q.groupby("f")]; J = J[:1500]
    with mp.get_context("spawn").Pool(2) as p: R = sum(p.imap_unordered(work, J, chunksize=20), [])
    r = pd.DataFrame(R, columns=["source_id", "m1", "plx", "P", "ci"] + [f"{a}{m}" for m in (33, 40, 60) for a in ("ruwe", "S", "rec")]); r.to_parquet(D + "inject.parquet"); print("injections", len(r))
