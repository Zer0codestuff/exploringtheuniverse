"""Pairs of fast nearby stars (lenses) and background sources that pass within reach during DR4 -> data/lensing/weigh/pairs.parquet.
Archive jobs are capped at 60 s and 50,000 rows: the lens list comes in parallax slices, then batches of lenses are uploaded and joined on position."""
import sys, os, io, time, re, hashlib; sys.path.insert(0, ".")
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
O = "data/lensing/weigh"; os.makedirs(O + "/up", exist_ok=True); B = "https://gea.esac.esa.int/tap-server/tap/async"
def job(q, up=None, tries=6):
    p = f"{O}/up/{hashlib.sha1((q + (up or '')).encode()).hexdigest()[:16]}.parquet"
    if os.path.exists(p): return pd.read_parquet(p)
    for k in range(tries):
        try:
            d = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=q); f = None
            if up: d["UPLOAD"] = "len,param:t"; f = dict(t=("t.vot", up, "application/x-votable+xml"))
            r = requests.post(B, data=d, files=f, allow_redirects=False, timeout=120); u = r.headers["location"]
            while (s := requests.get(u + "/phase", timeout=60).text.strip()) not in ("COMPLETED", "ERROR", "ABORTED"): time.sleep(3)
            if s == "COMPLETED":
                r = requests.get(u + "/results/result", timeout=300); x = pd.read_csv(io.BytesIO(r.content)); x.to_parquet(p); return x
            err = s + " ".join(re.sub("<[^>]+>", " ", requests.get(u, timeout=60).text).split())[-250:]
            if s == "ERROR": print(err, flush=True)
        except (requests.RequestException, KeyError, pd.errors.ParserError) as e: err = repr(e)[:200]
        time.sleep(8 * (k + 1))
    print("LOST", err, flush=True); return None
COL = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,bp_rp,ruwe,radial_velocity,teff,logg"
def lenses():
    f = O + "/lenses.parquet"
    if os.path.exists(f): return pd.read_parquet(f)
    W = 2 ** 55
    def part(lo, w, dep=0):
        x = job(f"SELECT {COL} FROM gaiadr4.gaia_source WHERE parallax>12 AND parallax_error<0.6 AND phot_g_mean_mag>=15 AND source_id BETWEEN {lo} AND {lo + w - 1}", tries=2)
        if x is None or len(x) >= 50000: return None if dep > 2 else pd.concat([y for j in range(4) if (y := part(lo + j * w // 4, w // 4, dep + 1)) is not None])
        return x[(x.parallax > 10 * x.parallax_error) & (np.hypot(x.pmra, x.pmdec) > 60)]
    with ThreadPoolExecutor(4) as ex: D = list(ex.map(lambda i: part(i * W, W), range(192)))
    print("slices", [None if d is None else len(d) for d in D]); n = pd.read_parquet("data/planets/eb/near.parquet"); n = n[(n.parallax > 12) & (np.hypot(n.pmra, n.pmdec) > 60) & (n.parallax > 10 * n.parallax_error) & (n.parallax_error < .6)]; d = pd.concat([n] + [x for x in D if x is not None]).drop_duplicates("source_id")[[c for c in COL.split(",") if c not in ("pmra_error", "pmdec_error", "teff", "logg")]].reset_index(drop=True); print("bright", len(n)); assert all(x is not None for x in D); d.to_parquet(f); return d
def vot(d): return '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="lid" datatype="long"/><FIELD name="lra" datatype="double"/><FIELD name="ldec" datatype="double"/><FIELD name="rad" datatype="double"/><DATA><TABLEDATA>' + "".join("<TR><TD>%d</TD><TD>%.9f</TD><TD>%.9f</TD><TD>%.7f</TD></TR>" % t for t in zip(d.source_id, d.ra, d.dec, d.rad)) + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
Q = "SELECT u.lid,b.source_id AS sid,b.ra AS sra,b.dec AS sdec,b.parallax AS splx,b.parallax_error AS seplx,b.pmra AS spmra,b.pmdec AS spmdec,b.phot_g_mean_mag AS sg,b.bp_rp AS sc,b.ruwe AS sruwe,b.astrometric_matched_transits AS nt FROM tap_upload.len AS u JOIN gaiadr4.gaia_source AS b ON 1=CONTAINS(POINT(u.lra,u.ldec),CIRCLE(b.ra,b.dec,u.rad))"
if __name__ == "__main__":
    l = lenses(); print(len(l), "lenses", flush=True); l = l.sort_values("parallax", ascending=False).reset_index(drop=True); pm = np.hypot(l.pmra, l.pmdec); l["rad"] = (np.minimum(9, .17 * l.parallax) + .00285 * pm) / 3600
    n = 1500; C = [l[i:i + n] for i in range(0, len(l), n)]
    if len(sys.argv) > 1: C = C[:int(sys.argv[1])]
    t = time.time()
    with ThreadPoolExecutor(4) as ex: D = list(ex.map(lambda c: job(Q, vot(c)), C))
    print("batches", len(D), "lost", sum(d is None for d in D), "largest", max(len(d) for d in D if d is not None), f"{time.time() - t:.0f} s"); d = pd.concat([x for x in D if x is not None]); d = d[d.sid != d.lid].merge(l.rename(columns=lambda c: "l_" + c).rename(columns=dict(l_source_id="lid")), on="lid"); d = d[(d.sg < 20.5) & ~(d.splx > .6 * d.l_parallax)]; d.to_parquet(O + "/pairs.parquet"); print(len(d), "pairs", d.lid.nunique(), "lenses", d.sid.nunique(), "sources")
