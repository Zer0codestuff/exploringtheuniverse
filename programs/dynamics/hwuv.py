"""Goal E (d): GALEX detections at the heavy white dwarf systems and at 80 ordinary ones; hosts' transverse velocity and metallicity"""
import sys, json, time, requests, numpy as np, pandas as pd; sys.path.insert(0, "."); from gdr4 import tap; import ids
D = pd.read_csv("nodes/heavy-white-dwarfs-eccentric-orbits/orbits.csv.gz"); D = ids.chk(D); D = D[D.dark & ((D.A / D.A_dr4 - 1).abs() < .1)]; q = pd.concat([D[D.M2_if_dark.between(.95, 1.2)].assign(k="heavy"), D[D.M2_if_dark.between(.55, .8)].sample(80, random_state=1).assign(k="ordinary")])
a = tap.tap(f"select source_id, pmra, pmdec, parallax as plx from gaiadr4.all_source_astrometry where source_id in ({','.join(map(str, q.source_id))})", "uv"); b = tap.tap(f"select source_id, mh_gspphot, teff_gspphot from gaiadr4.ap_xp where source_id in ({','.join(map(str, q.source_id))})", "uv"); q = q.merge(a, on="source_id", how="left").merge(b, on="source_id", how="left"); q["vt"] = 4.74 * np.hypot(q.pmra, q.pmdec) / q.parallax
def cone(ra, dec, svc, rad):
    for t in range(4):
        try: return requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(dict(service=svc, params=dict(ra=ra, dec=dec, radius=rad), format="json", pagesize=200, page=1))}, timeout=90).json()["data"]
        except Exception: time.sleep(5)
    return None
o = []
for r in q.itertuples():
    c = cone(r.ra, r.dec, "Mast.Galex.Catalog", .005); f = cone(r.ra, r.dec, "Mast.Caom.Cone", .005); f = [x["filters"] for x in f or [] if x["obs_collection"] == "GALEX"]; c = [x for x in c or [] if x["distance_arcmin"] < 5 / 60]
    o.append(dict(source_id=r.source_id, nuv_seen="NUV" in f, fuv_seen="FUV" in f, nuv=min([x["nuv_mag"] for x in c if x["nuv_mag"] > 0], default=np.nan), fuv=min([x["fuv_mag"] for x in c if x["fuv_mag"] > 0], default=np.nan)))
q = q.merge(pd.DataFrame(o), on="source_id"); q.to_csv("data/dynamics/hw/uv.csv", index=False)
for k, x in q.groupby("k"): print(k, len(x), "NUV field", x.nuv_seen.sum(), "FUV field", x.fuv_seen.sum(), "NUV det", x.nuv.notna().sum(), "FUV det", x.fuv.notna().sum(), "median vt %.0f, share > 100 km/s %.2f, median [M/H] %.2f" % (x.vt.median(), (x.vt > 100).mean(), x.mh_gspphot.median()))
print(q[q.fuv.notna()][["k", "source_id", "G", "bp_rp", "M1", "M2_if_dark", "P", "e", "nuv", "fuv", "vt", "mh_gspphot", "parallax"]].round(2).to_string(index=False))
