"""Dereddened M_G, colour, Teff, radius, HB offset and metallicity columns for cluster and field giants -> data/clusters/props.parquet
E(B-V): Harris 2010 for clusters, 0.86 x SFD for the field (all behind the dust at |b| > 10, D > 2 kpc). A_G = 2.74 E, E(BP-RP) = 1.339 E (Casagrande & VandenBerg 2018).
Teff(BP-RP, [Fe/H]) for giants from Mucciarelli+ 2021, BC_G from Andrae+ 2018, M_bol,sun = 4.74."""
import re, numpy as np, pandas as pd
from astropy.io import fits
def harris():
    L = open("data/clusters/mwgc.dat").read().split("\n"); a = [i for i, l in enumerate(L) if "[Fe/H] wt" in l][0]; R = {}
    for l in L[a + 1:]:
        if re.search(r"ID\s+v_r", l): break
        if len(l) < 60: continue
        n = l[:13].strip().replace(" ", "_")
        try: R[n] = dict(feh=float(l[13:18]), ebv=float(l[23:29]), vhb=float(l[29:35]) if l[29:35].strip() else np.nan, dmv=float(l[35:41]))
        except ValueError: pass
    return pd.DataFrame(R).T
def sfd(l, b):
    o = np.full(len(l), np.nan)
    for h, n in (("ngp", 1), ("sgp", -1)):
        with fits.open(f"data/clusters/sfd/SFD_dust_4096_{h}.fits") as f: d, H = f[0].data, f[0].header
        m = b * n >= 0; L, B = np.radians(l[m]), np.radians(b[m]); r = np.sqrt(1 - n * np.sin(B)); x = r * np.cos(L) * 2048 + H["CRPIX1"] - 1; y = -n * r * np.sin(L) * 2048 + H["CRPIX2"] - 1; o[m] = d[np.clip(np.round(y).astype(int), 0, 4095), np.clip(np.round(x).astype(int), 0, 4095)]
    return .86 * o
def teff(c, z): return 5040 / (.5323 + .4775 * c - .0344 * c ** 2 - .0110 * z - .0020 * z ** 2 - .0009 * z * c)
def bc(T): d = T - 5772; return np.where(T > 4000, 6e-2 + 6.731e-5 * d - 6.647e-8 * d ** 2 + 2.859e-11 * d ** 3 - 7.197e-15 * d ** 4, 1.749 + 1.977e-3 * d + 3.737e-7 * d ** 2 - 8.966e-11 * d ** 3 - 4.183e-14 * d ** 4)
def fill(d):
    d["MG0"] = d.phot_g_mean_mag - 5 * np.log10(d.D * 100) - 2.74 * d.ebv; d["c0"] = d.bp_rp - 1.339 * d.ebv; T = teff(d.c0.clip(.3, 2.5), d.feh.fillna(-1)); d["teff"] = T; d["Rs"] = 10 ** (-.2 * (d.MG0 + bc(T) - 4.74)) * (5772 / T) ** 2; return d
if __name__ == "__main__":
    h = harris(); s = pd.read_parquet("data/clusters/stars.parquet"); s = s[s.mem & (s.phot_g_mean_mag < 16.05)][["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp"]]; miss = sorted(set(s.cluster) - set(h.index)); print("no Harris entry:", miss)
    s = s.join(h[["feh", "ebv", "vhb", "dmv"]], on="cluster"); f = pd.read_parquet("data/clusters/field90.parquet"); f = f[f.vt > 180]; ap = pd.read_parquet("data/clusters/ap_ApRvs.parquet", columns=["source_id", "mh_gspspec_calib"]).set_index("source_id"); f["ebv"] = sfd(f.l.values, f.b.values); f["feh"] = f.source_id.map(ap.mh_gspspec_calib); f = f[["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp", "feh", "ebv", "l", "b", "vt"]]
    d = fill(pd.concat([s, f], ignore_index=True)); d.to_parquet("data/clusters/props.parquet"); print(d.groupby(d.cluster == "FIELD")[["ebv", "MG0", "c0", "teff", "Rs", "feh"]].describe().T.unstack().round(2).to_string())
    q = d[d.cluster == "NGC_104"]; print("47 Tuc clump check: MG0 mode at", np.histogram(q[q.c0.between(1, 1.25)].MG0, np.arange(-1, 2.5, .1)))
