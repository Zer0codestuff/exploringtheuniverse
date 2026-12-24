"""Round 10: likelihood of the C-19 stars under every single model stream, all classes, old and light parents included. stall.py both|new|desi [pairs]"""
import sys; w = sys.argv[1]; pb = sys.argv[2] if len(sys.argv) > 2 else ".1"; src = open("programs/clusters/src/stlike.py").read().split("if __name__")[0]; import re; src = re.sub(r'for f in sorted\(.*\):\n', 'for f in sorted(glob.glob(S.O + "sim/C-19_*.npz")):\n', src); sys.argv = ["x", "0"] + ([w, pb] if w != "desi" else []); exec(compile(src, "stlike", "exec"))
Yo = np.stack([D["V"], D["al"], D["ac"]], 1); r = {}
for k, (f, Z) in C.items(): r.setdefault(cl(k), []).append(best(Yo, Z))
top = max(np.logaddexp.reduce(v) - np.log(len(v)) for v in r.values()); print(w, N, "stars; class: mean likelihood (ln, below best), median, best single, streams")
for c, v in sorted(r.items(), key=lambda z: -np.logaddexp.reduce(z[1]) + np.log(len(z[1]))): print("%-10s %6.1f %6.1f %6.1f %d" % (c, np.logaddexp.reduce(v) - np.log(len(v)) - top, np.median(v) - top, max(v) - top, len(v)))
