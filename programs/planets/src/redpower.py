"""Forecast for order B: can the HEAVY red hosts tell a white dwarf share of 1.0 from 0.4 at 2 sigma? The measured g of every HEAVY star is deleted before anything is computed and replaced by simulated ones.
Cooling limit T0 fixed at 11.5 Gyr (best of the control) and 8 (young, favourable)."""
import sys; TS = [float(sys.argv[1])]; NS = sys.argv[1]; sys.argv = ['x', 'control']; s = open('programs/planets/src/redtest.py').read(); s = s[:s.index("L = S[S.grp == 'LIGHT']")].replace("redtest_{st}", "redpower_tmp" + NS); exec(s); rg = np.random.default_rng(7)
H = S[(S.grp == 'HEAVY') & ~S.index.isin((312030271703261440, 1655320150095987968))].copy(); H[['gmag', 'gr', 'x']] = np.nan; R0 = list(H.itertuples()); o2 = open('programs/planets/out/redpower_' + NS + '.txt.tmp', 'w')
def say2(*a): print(*a, flush=True); print(*a, file=o2, flush=True)
say2('HEAVY with usable r and i, without the two known: %d; median mass %.2f, distance %.0f pc' % (len(R0), H.m2.median(), 1000 / H.parallax.median()))
def flg(m, D_, age): a, w = GM[m]; return flux(np.array([np.interp(age, a, w[:, j], right=40) for j in range(3)]) + D_)
def gtrue(r, age): m = round(np.clip(round((r.m2 + .08 * rg.normal()) / .02) * .02, .4, 1.36), 2); W = flg(m, 5 * np.log10(100 / r.parallax) + .1, age); rh, ih = max(flux(r.rmag) - W[1], .05 * flux(r.rmag)), max(flux(r.imag) - W[2], .05 * flux(r.imag)); mr, mi = -2.5 * np.log10([rh, ih]); return -2.5 * np.log10(flux(mr + loc(mr - mi, r.sv)) + W[0])
def noise(r): s_0, w, t = P0[r.sv]; return rg.choice(t) + .2 * rg.normal() if rg.random() < .8 * w and len(t) else rg.normal() * np.hypot(s_0, r.e)
F = np.linspace(0, 1, 51)
def like(fr, T0):
    M, Z = [], []
    for r in R0:
        g = (gtrue(r, rg.uniform(0, T0)) if rg.random() < fr else r.rmag + loc(r.ri, r.sv)) + noise(r); q = r._replace(gmag=g); M.append(over(prof(q, 1), T0)); Z.append(float(p0(g - r.rmag - loc(r.ri, r.sv), r.e, r.sv)))
    M, Z = np.array(M), np.array(Z); return np.array([np.log(f * M + (1 - f) * Z).sum() for f in F])
import time; t0 = time.time(); N = 40; i4 = 20
for T0 in TS:
    res = {}
    for fr in (1, .4, 0):
        V = np.array([like(fr, T0) for _ in range(N)]); d = V[:, -1] - V[:, i4]; b = F[V.argmax(1)]; res[fr] = d
        say2('T0 %4.1f, true share %.1f: best share median %.2f (68%% %.2f to %.2f); ln L(1.0) - ln L(0.4) median %.1f; excludes 0.4 at 2 sigma in %.2f, excludes 1.0 at 2 sigma in %.2f; ln L(1) - ln L(0) median %.1f' % (T0, fr, *np.percentile(b, [50, 16, 84]), np.median(d), ((V.max(1) - V[:, i4]) > 2).mean() if fr == 1 else ((V.max(1) - V[:, i4]) > 2).mean(), ((V.max(1) - V[:, -1]) > 2).mean(), np.median(V[:, -1] - V[:, 0])))
    a, c = res[1], res[.4]; say2('        distance of the two cases in ln L ratio: %.1f sigma' % ((a.mean() - c.mean()) / np.sqrt((a.var() + c.var()) / 2)))
    print(round(time.time() - t0), 's')
o2.close(); import os; os.rename('programs/planets/out/redpower_' + NS + '.txt.tmp', 'programs/planets/out/redpower_' + NS + '.txt'); os.remove('programs/planets/out/redpower_tmp' + NS + '.txt')
