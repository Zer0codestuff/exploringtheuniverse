"""Forecast only: do white dwarfs fall in the Galaxy like living stars? Real pair numbers from El-Badry et al. 2021 (Gaia EDR3). The direction of the pairs is NOT read. A difference D of the free fall shifts the white dwarf by 4.2 D g_gal a^3/(G M) (microcanonical average of a thermal orbit in a weak constant field)."""
import gzip, re, numpy as np
f = gzip.open("data/dynamics/prop/eb21.fits.gz", "rb"); f.read(2880)      # empty primary header
h = b""
while b"END     " not in h[-2880:]: h += f.read(2880)
H = {h[i:i + 8].decode().strip(): h[i + 10:i + 80].decode().split("/")[0].strip().strip("'").strip() for i in range(0, len(h), 80)}; n, w = int(H["NAXIS2"]), int(H["NAXIS1"]); S = {"D": ">f8", "E": ">f4", "K": ">i8", "J": ">i4", "I": ">i2", "L": "S1", "B": "u1"}; dt = []
for i in range(1, int(H["TFIELDS"]) + 1): a, b = re.match(r"(\d*)([A-Z])", H[f"TFORM{i}"]).groups(); dt.append((H[f"TTYPE{i}"], f"S{a}") if b == "A" else (H[f"TTYPE{i}"], S[b]) if a in ("", "1") else (H[f"TTYPE{i}"], S[b], (int(a),)))
dt = np.dtype(dt); assert dt.itemsize == w, (dt.itemsize, w); C = ["sep_AU", "R_chance_align", "binary_type", "parallax1", "phot_g_mean_mag1", "phot_g_mean_mag2"]; O = {c: [] for c in C}; left = n
while left: k = min(left, 60000); x = np.frombuffer(f.read(k * w), dt); left -= k; [O[c].append(x[c].copy()) for c in C]
O = {c: np.concatenate(v) for c, v in O.items()}; s, R, t = O["sep_AU"], O["R_chance_align"], O["binary_type"]; print("pairs", n, {a.decode(): int(((t == a) & (R < .1)).sum()) for a in np.unique(t)})
np.savez("data/dynamics/prop/eb21_seps.npz", s=s, R=R, t=t); g_gal, g1 = 2.15e-10, 5.93e-11 * 1.2; tot = {}
for lab, k in (("white dwarf + living star", np.char.find(t, b"WDMS") >= 0), ("two living stars", np.char.find(t, b"MSMS") >= 0)):
    acc = 0
    for lo, hi in ((1e3, 3e3), (3e3, 1e4), (1e4, 2e4), (2e4, 5e4)):
        m = k & (R < .1) & (s >= lo) & (s < hi); N = m.sum(); a = np.median(s[m]); r = 4.2 * g_gal / (g1 * (1e4 / a)**2); e = .58 / np.sqrt(N) / r; acc += e**-2; print(f"{lab}: {lo:.0f} to {hi:.0f} au, {N} pairs, shift per unit D {r:.2f}, error of D {e:.5f}, all closer bins together {acc**-.5:.5f}")
