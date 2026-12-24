"""Round 10: single exposure speeds of very metal-poor stars (and of all C-19 stars) from the DESI DR1 star catalogue. Streams each rvpix_exp file, keeps few columns. desiexp.py <survey-program> ..."""
import sys, os, re, urllib.request, numpy as np, pandas as pd
U = "https://data.desi.lbl.gov/public/dr1/vac/dr1/mws/iron/v1.0/rv_output/240521/rvpix_exp-%s.fits"; O = "data/clusters/r11/desiexp/"; T = {"L": "?", "X": "u1", "B": "u1", "I": ">i2", "J": ">i4", "K": ">i8", "A": "S", "E": ">f4", "D": ">f8"}; ids = set(pd.read_parquet("data/clusters/r11/c19.parquet").TARGETID)
def exact(f, n):
    b = bytearray()
    while len(b) < n:
        c = f.read(n - len(b))
        if not c: raise EOFError(len(b))
        b += c
    return bytes(b)
def header(f):
    h = {}
    while True:
        b = exact(f, 2880).decode("latin1")
        for i in range(0, 2880, 80):
            c = b[i:i + 80]
            if c[:8].strip() == "END": return h
            if c[8] == "=": v = c[10:]; h[c[:8].strip()] = v.split("'")[1].strip() if v.strip().startswith("'") else v.split("/")[0].strip()
def dt(h):
    r = []
    for i in range(1, int(h["TFIELDS"]) + 1): m = re.match(r"(\d*)([A-Z])", h["TFORM%d" % i]); k = int(m[1] or 1); r.append((h["TTYPE%d" % i], "S%d" % k if m[2] == "A" else T[m[2]], () if k == 1 or m[2] == "A" else (k,)))
    return np.dtype(r)
for s in sys.argv[1:]:
    if os.path.exists(O + s + ".parquet"): continue
    f = urllib.request.urlopen(U % s, timeout=120); h = header(f); assert h.get("NAXIS", "0") == "0"; h = header(f); d = dt(h); assert d.itemsize == int(h["NAXIS1"]), (d.itemsize, h["NAXIS1"]); n = int(h["NAXIS2"]); want = [c for c in ("VRAD", "VRAD_ERR", "LOGG", "TEFF", "FEH", "VSINI", "CHISQ_TOT", "RVS_WARN", "REF_ID", "TARGETID", "SN_R", "SN_B", "SN_Z", "SUCCESS", "RR_SPECTYPE", "EXPID", "MJD", "NIGHT", "FIBER", "TARGET_RA", "TARGET_DEC", "HEALPIX") if c in d.names]
    if s == sys.argv[1]: print(h.get("EXTNAME"), n, d.names, flush=True)
    R = []; i = 0
    while i < n:
        k = min(100000, n - i); a = np.frombuffer(exact(f, k * d.itemsize), d); i += k; q = ((a["FEH"] < -2.2) & (a["VRAD_ERR"] < 15)) | np.isin(a["TARGETID"], list(ids)); a = a[q]; R.append(pd.DataFrame({c: (a[c].astype(a[c].dtype.newbyteorder("=")) if a[c].dtype.kind != "S" else a[c].astype(str)) for c in want}))
    R = pd.concat(R).assign(pp=s); R.to_parquet(O + s + ".parquet"); print(s, n, "kept", len(R), "C-19", R.TARGETID.isin(ids).sum(), flush=True)
