"""Legacy Surveys cutouts (21 arcsec) of the pairs in scene.pkl -> data/lensing/qso/cut/all.png"""
import pandas as pd, requests, glob, os; from PIL import Image, ImageDraw
S = pd.read_parquet("data/lensing/qso/S.parquet").set_index("source_id"); o = pd.read_pickle("data/lensing/qso/scene.pkl"); [os.remove(f) for f in glob.glob("data/lensing/qso/cut/*.jpg")]; L = []
for s, n, p in zip(o.source_id, o.name, o.sep):
    if p > 430: continue
    r = S.loc[s]
    for layer in ("ls-dr10", "ls-dr9-north"):
        q = requests.get("https://www.legacysurvey.org/viewer/jpeg-cutout", params=dict(ra=r.ra, dec=r.dec, layer=layer, pixscale=.131, size=160), timeout=90)
        if q.status_code == 200 and len(q.content) > 3000: f = f"data/lensing/qso/cut/{s}.jpg"; open(f, "wb").write(q.content); L.append((f, n, p)); break
    else: print("no image", n)
W = Image.new("RGB", (8 * 245, ((len(L) + 7) // 8) * 262))
for i, (f, n, p) in enumerate(L): W.paste(Image.open(f).resize((240, 240)), ((i % 8) * 245, (i // 8) * 262 + 18)); ImageDraw.Draw(W).text(((i % 8) * 245 + 3, (i // 8) * 262 + 3), f"{n[:24]} {p:.0f} mas", fill="white")
W.save("data/lensing/qso/cut/all.png"); print(len(L))
