"""All systems of up to four red dwarfs (a+b around c+d): host mass inferred from the summed K light, companion mass inferred from the pull as if dark. Largest fake companion mass per inferred host mass. Also metal-poor or metal-rich stars: the faint ones 0.3 mag off the light scale."""
import cut_md as C, numpy as np; from cut_md import *
def run(dG=0., n=4_000_000, seed=1):
    g = np.random.default_rng(seed); m = g.uniform(.075, .66, (n, 4)); m[:, 1] *= g.random(n) < .75; m[:, 3] *= g.random(n) < .5; m = np.where(m < .075, 0, m); br = m.max(1, keepdims=True)
    def L(k): f = 10**(-.4 * np.interp(m, F.MS, F.TS[:, k])); f = np.where(m > 0, f, 0); return np.where(m < .8 * br, f * 10**(-.4 * dG), f)
    G, K = L(0), L(5); mk = -2.5 * np.log10(K.sum(1)); m1 = mann(mk); X = m[:, 0] + m[:, 1]; Y = m[:, 2] + m[:, 3]; M = X + Y; lx = (G[:, 0] + G[:, 1]) / G.sum(1); pull = np.abs(X / M - lx) * M**(1 / 3); m2 = comp(pull**3, m1, 60); return m1, m2, m, X / M - lx
if __name__ == "__main__":
    for dG in (0., .3, -.3):
        r = [run(dG, seed=s) for s in range(3)]; m1, m2 = (np.concatenate([x[i] for x in r]) for i in (0, 1)); m = np.concatenate([x[2] for x in r]); print("light of the smaller stars off by", dG, "mag")
        for lo in np.arange(.30, .62, .04):
            k = np.flatnonzero((m1 > lo) & (m1 < lo + .04)); i = k[m2[k].argmax()]; print(f"   host {lo:.2f} to {lo + .04:.2f}: largest fake companion {m2[i]:.3f} from {np.round(m[i], 2)}")
