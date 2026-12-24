"""How many sources does DR4 list within 0.6 arcsec of each named pair? gaia_source and Gaia's own quasar companion search (grav_lens_component)."""
import sys; sys.path.insert(0, "."); import pandas as pd, numpy as np; from concurrent.futures import ThreadPoolExecutor; from gdr4.tap import tap
t = pd.read_csv("nodes/gaia-dr4-quasar-pairs-hubble-check/data/hubble_gaia_table.csv", dtype={"gaia_source_id": "Int64"}).dropna(subset=["gaia_source_id"]); p = pd.read_csv("nodes/dark-matter-not-billion-sun-black-holes/pairs.csv")
nm = {**{int(s): n for s, n in zip(t.gaia_source_id, t.target)}, **dict(zip(p.source_id, p.name))};
if __name__ == "__main__":
    ids = list(nm); D = []; C = 2 ** 35      # same HEALPix level 12 cell (51 arcsec): fast, index on source_id
    for k in range(0, len(ids), 12): D.append(tap("select source_id, ra, dec, phot_g_mean_mag as g from gaiadr4.gaia_source where " + " or ".join(f"source_id between {i // C * C} and {i // C * C + C - 1}" for i in ids[k:k + 12]))); print(k, len(D[-1]), flush=True)
    d = pd.concat(D).drop_duplicates("source_id").set_index("source_id"); O = []
    for i in ids:
        if i not in d.index: print("not in gaia_source", i, nm[i]); continue
        r = d.loc[i]; q = d[(d.index // C == i // C) & (d.index != i)]; x, y = (q.ra - r.ra) * 3.6e6 * np.cos(np.radians(r.dec)), (q.dec - r.dec) * 3.6e6; h = np.hypot(x, y)
        for a, b, c, e, g in zip(q.index, x, y, h, q.g):
            if e < 700: O.append(dict(name=nm[i], source_id=i, G=r.g, neighbour=a, g=g, sep=e, pa=np.degrees(np.arctan2(b, c)) % 360))
    o = pd.DataFrame(O); o.to_csv("data/lensing/qso/dr4rows.csv", index=False); print(o.round(2).to_string())
