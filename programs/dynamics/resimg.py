"""Gaia DR4 residual images: fetch from DataLink, cache as compact npz (flux, error, nobs, mask), photometry of the strongest companion-like peak.
Pixel 30 mas, offsets +E, +N from the target. fetch(ids, nproc); get(sid) -> dict or None."""
import io, os, sys, time, zipfile, numpy as np, requests
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); OUT = ROOT + "/data/dynamics/resimg"; URL = "https://gea.esac.esa.int/data-server/data"; PX = 30.0
yy, xx = np.mgrid[:102, :102]; DX, DY = (xx - 50.5) * PX, (yy - 50.5) * PX; RR = np.hypot(DX, DY); PA = np.degrees(np.arctan2(DX, DY)) % 360


def _get(part):
    from astropy.io import fits
    for a in range(5):
        try:
            r = requests.post(URL, data=dict(ID=",".join(map(str, part)), RETRIEVAL_TYPE="RESIDUAL_IMAGE", DATA_STRUCTURE="DATAMODEL_STANDARD", FORMAT="fits", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600)
            if r.status_code != 200 and b"No " in r.content[:400]: break
            z = zipfile.ZipFile(io.BytesIO(r.content)); n = 0; got = set()
            for f in z.namelist():
                if not f.endswith(".fits"): continue
                h = fits.open(io.BytesIO(z.read(f))); s = int(h[0].header["ID"]); got.add(s); n += 1
                np.savez_compressed(f"{OUT}/{s}.npz", f=h[1].data.astype("f4"), e=h[2].data.astype("f4"), n=h[3].data.astype("i2"), m=h[4].data.astype("u1"))
            for s in part:
                if s not in got: open(f"{OUT}/{s}.none", "w").close()
            return n
        except Exception as e: err = repr(e)[:150]; time.sleep(3 * 2 ** a)
    print("fail", part[0], err if "err" in dir() else r.content[:200], flush=True); return 0


def fetch(ids, nproc=4, chunk=25):
    os.makedirs(OUT, exist_ok=True); have = {x.split(".")[0] for x in os.listdir(OUT)}; ids = [int(i) for i in dict.fromkeys(map(int, ids)) if str(int(i)) not in have]; t = time.time()
    with ThreadPoolExecutor(nproc) as p: n = sum(p.map(_get, [ids[k:k + chunk] for k in range(0, len(ids), chunk)]))
    print(f"{len(ids)} asked, {n} images, {time.time()-t:.0f}s", flush=True)


def get(s):
    p = f"{OUT}/{int(s)}.npz"
    return {k: v.astype(float) for k, v in np.load(p).items()} if os.path.exists(p) else None
