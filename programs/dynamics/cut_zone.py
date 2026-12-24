"""Largest companion mass, if taken as dark, that light-emitting companions can fake beside a red dwarf of mass M: one dwarf or a close pair, none more massive than the host. Above it a companion must be dark."""
import cut_md as C, numpy as np; from cut_md import *
def mmax(M, extra=0.):
    x = np.arange(.075, M + 1e-6, .005); a, b = np.meshgrid(x, x); k = a >= b; a, b = a[k], b[k]; f = lambda m: 10**(-.4 * F.absmag(m)[:, 0]); L = f(np.array([M]))[0]; l2, l1 = (f(a) + f(b)) / L, f(x) / L; s = (F.Apull(M, a + b, l2) * (1 + extra)); s1 = F.Apull(M, x, l1); g = np.linspace(.05, 1, 2000); inv = lambda p: float(np.interp(p, A(g, M), g)); i = s.argmax(); return inv(s1.max()), inv(s.max()), round(a[i], 3), round(b[i], 3), l2[i]
if __name__ == "__main__":
    for M in np.arange(.30, .63, .04): print(round(M, 2), "single dwarf fakes up to %.3f | pair up to %.3f (%.2f + %.2f, light ratio %.2f)" % mmax(M))
