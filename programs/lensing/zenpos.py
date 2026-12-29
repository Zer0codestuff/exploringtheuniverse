"""Match our stars and quasars by POSITION (3 arcsec) with Skydex entries and with every table that has coordinate columns."""
import io, re, sys, zipfile, warnings, json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "data/lensing/zen"; C = R / "ours.csv"
T = pd.read_csv(C, dtype={"name": str}) if C.exists() else None
def near(ra, de, tag):
    ra, de = (pd.to_numeric(pd.Series(x), errors="coerce").to_numpy(float) for x in (ra, de)); out = []
    for n, a, d in zip(T.name, T.ra, T.dec):
        s = np.hypot((ra - a + 180) % 360 - 180, 0) * np.cos(np.radians(d)); r = np.hypot(s, de - d) * 3600
        if np.nanmin(np.r_[r, 1e9]) < 3: out.append(f"{n} {tag} {np.nanmin(r):.2f} arcsec")
    return out
def table(name, b):
    try: h = b[:200000].decode("utf8", "replace")
    except Exception: return []
    line = next((l for l in h.splitlines() if l and not l.startswith("#")), "")
    sep = max(",\t|;", key=line.count); cols = [c.strip().strip('"') for c in line.split(sep)]
    rc = [c for c in cols if re.fullmatch(r"(gaia_?|s_|mean_?)?(ra|raj2000|ra_icrs|_ra|alpha)(_?deg|_j2000|j2000|_icrs|_gaia|mean|0)?", c, re.I)]
    dc = [c for c in cols if re.fullmatch(r"(gaia_?|s_|mean_?)?(de|dec|dej2000|decj2000|de_icrs|_de|_dec|delta)(_?deg|_j2000|j2000|_icrs|_gaia|mean|0)?", c, re.I)]
    if not rc or not dc: return []
    t = pd.read_csv(io.BytesIO(b), sep=sep, comment="#", usecols=lambda c: c.strip() in (rc[0], dc[0]), on_bad_lines="skip", low_memory=False)
    t.columns = [c.strip() for c in t.columns]
    return near(t[rc[0]], t[dc[0]], name) + [f"_n {len(t)}"]
def look(p):
    try:
        b = p.read_bytes(); nm = str(p.relative_to(ROOT))
        if p.suffix == ".zip":
            z = zipfile.ZipFile(io.BytesIO(b)); return [o for i in z.infolist() if i.filename.endswith((".csv", ".tsv", ".txt")) and i.file_size < 2e8 for o in table(nm + "!" + i.filename, z.read(i))]
        if p.suffix == ".gz":
            import gzip; b = gzip.decompress(b)
        if p.suffix == ".parquet":
            import pyarrow.parquet as pq; s = {c.lower(): c for c in pq.read_schema(p).names}
            a = next((s[c] for c in ("ra", "ra_deg", "raj2000") if c in s), None); d = next((s[c] for c in ("dec", "dec_deg", "dej2000") if c in s), None)
            if not a or not d: return []
            t = pq.read_table(p, columns=[a, d]).to_pandas(); return near(t[a], t[d], nm)
        return table(nm, b)
    except Exception as e: return [f"_err {p.name} {str(e)[:80]}"]
if __name__ == "__main__":
    out = []
    for p in (ROOT / "data/skydex/repo/findings").rglob("*.md"):
        x = p.read_text(errors="replace"); a = re.findall(r"ra_deg: *([\d.]+)", x); d = re.findall(r"dec_deg: *'?([-+\d.]+)", x)
        n = min(len(a), len(d))
        if n: out += near(a[:n], d[:n], p.name)
    print("skydex front matter:", *out, sep="\n  ")
    fs = [p for q in sys.argv[1:] for p in (ROOT / q).rglob("*") if p.suffix in (".csv", ".tsv", ".zip", ".gz", ".parquet", ".dat") and ".git" not in p.parts and p.is_file()]
    rows = 0; err = 0
    with ProcessPoolExecutor(3) as ex:
        for o in ex.map(look, fs, chunksize=8):
            for l in o:
                if l.startswith("_n"): rows += int(l[3:])
                elif l.startswith("_err"): err += 1; print(l)
                else: print(l)
    print(len(fs), "files,", rows, "rows,", err, "unreadable")
