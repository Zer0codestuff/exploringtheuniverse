"""Close pairs inside Euclid DR1 (VIS mosaics, ESA archive) and the Roman commissioning images (skycell names of the public bucket). usage: footprint.py <csv source_id,ra,dec>"""
import sys, io, re, requests, numpy as np, pandas as pd; D = "data/lensing/qso/"; import os
L = pd.read_csv(sys.argv[1]).dropna(subset=["ra"]); f = D + "euclid_tiles.csv"
if not os.path.exists(f):
    t = requests.get("https://eas.esac.esa.int/tap-server/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=100000, QUERY="select tile_index,ra,dec,fov,release_name,file_name,file_path,category,purpose from dr1.mosaic_product where instrument_name='VIS'"), timeout=600).text; open(f, "w").write(t)
E = pd.read_csv(f); P = np.array([[float(v) for v in s.strip("()").split(",")] for s in E.fov]); r, d = P[:, ::2], P[:, 1::2]; print("Euclid VIS mosaics", len(E), E.category.unique(), "tiles", E.tile_index.nunique())
O = []
for x in L.itertuples():
    k = np.flatnonzero((np.abs(E.dec.values - x.dec) < .5)); 
    for i in k:
        a = (r[i] - x.ra + 180) % 360 - 180; b = d[i] - x.dec; c = np.roll(a, -1) * b - a * np.roll(b, -1)
        if np.abs(a).max() < 20 and ((c > 0).all() or (c < 0).all()):      # tiles on the other side of the sky wrap around
            O.append((x.source_id, x.ra, x.dec, E.tile_index[i], E.release_name[i], E.file_name[i], E.file_path[i], E.purpose[i]))
O = pd.DataFrame(O, columns="source_id ra dec tile release file path purpose".split()); O.to_csv(D + "euclid_hits.csv", index=False); print("Euclid: objects inside", O.source_id.nunique(), "of", L.source_id.nunique())
g = D + "roman_cells.txt"
if not os.path.exists(g):
    N = set(); u = "https://stpubdata.s3.amazonaws.com/"; ls = lambda p: re.findall(r"<CommonPrefixes><Prefix>([^<]+)", requests.get(u, params={"list-type": 2, "prefix": p, "delimiter": "/"}, timeout=60).text)
    for p in ls("roman/public/"):
        c = 0; tok = None
        for l in ("L3/", "L4/"):
            tok = None
            for _ in range(400):
                q = {"list-type": 2, "prefix": p + l}; q.update({"continuation-token": tok} if tok else {}); t = requests.get(u, params=q, timeout=60).text; n = set(re.findall(r"\d{3}[pm]\d{2}x\d+y\d+", t)); N |= {p + m for m in n}; c += len(n); m = re.search(r"<NextContinuationToken>([^<]+)", t)
                if not m: break
                tok = m.group(1)
        print(p, c, flush=True)
    open(g, "w").write("\n".join(sorted(N)))
C = [x.strip() for x in open(g) if x.strip()]; print("Roman skycells", len(C)); W = []
for c in C:
    m = re.search(r"(\d{3})([pm])(\d{2})x(\d+)y(\d+)", c); W.append((c, int(m[1]), int(m[3]) * (1 if m[2] == "p" else -1), int(m[4]) - 50, int(m[5]) - 50))
W = pd.DataFrame(W, columns="cell ra0 dec0 x y".split())
for (a0, d0), w in W.groupby(["ra0", "dec0"]):
    a, b = np.radians(L.ra - a0), np.radians(L.dec); c0 = np.radians(d0); cc = np.sin(c0) * np.sin(b) + np.cos(c0) * np.cos(b) * np.cos(a); X = np.degrees(np.cos(b) * np.sin(a) / cc); Y = np.degrees((np.cos(c0) * np.sin(b) - np.sin(c0) * np.cos(b) * np.cos(a)) / cc)
    for s, x, y, z in zip(L.source_id, X, Y, cc):
        if z > .99:
            e = np.hypot(w.x * 4.6 / 60 + x, w.y * 4.6 / 60 - y); e2 = np.hypot(w.x * 4.6 / 60 - x, w.y * 4.6 / 60 - y); m = min(e.min(), e2.min())
            if m < .15: print("Roman near:", s, a0, d0, "nearest cell centre (deg)", round(m, 3), w.cell.iloc[int(np.argmin(np.minimum(e, e2)))])
print("done")
