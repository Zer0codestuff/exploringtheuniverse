"""Stream Gaia DR4 RvsMeanSpectrum files into dense arrays."""
import io, os, sys, time
import numpy as np, pandas as pd, pyarrow.parquet as pq, requests
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
D = ROOT + "/data/life/"
CDN = "https://cdn.gea.esac.esa.int/"
NB = 961
WL = 846 + 0.025 * np.arange(NB)
CC = 299792.458

def files():
    d = pd.read_parquet(D + "files_RvsMeanSpectrum.parquet")
    d = d[d.key.str.endswith(".parquet")].sort_values("key").reset_index(drop=True)
    d["dev"] = np.arange(len(d)) % 100 == 50
    return d

def get(key, size, keep=False, retries=10):
    p = D + "raw/" + os.path.basename(key)
    if os.path.exists(p):
        return open(p, "rb").read()
    for k in range(retries):
        try:
            r = requests.get(CDN + key, timeout=(20, 300))
            if r.status_code == 200 and len(r.content) == size:
                if keep:
                    open(p, "wb").write(r.content)
                return r.content
            err = (r.status_code, len(r.content))
        except requests.RequestException as e:
            err = repr(e)[:100]
        time.sleep(min(120, 5 * 2 ** k))
    raise IOError(f"{key} {err}")

def _dense(col, dtype):
    c = col.combine_chunks()
    v = c.flatten() if hasattr(c, "flatten") else c
    a = v.to_numpy(zero_copy_only=False).astype(dtype, copy=False)
    n = len(c)
    assert len(a) == n * NB, (len(a), n)
    return a.reshape(n, NB)

def groups(buf, chunk=5000):
    """Yield (meta DataFrame, flux, err, nccd) in chunks of spectra."""
    p = pq.ParquetFile(io.BytesIO(buf))
    for g in range(p.metadata.num_row_groups):
        T = p.read_row_group(g)
        f = _dense(T["flux"], np.float32); e = _dense(T["flux_error"], np.float32); n = nccd(T)
        m = T.select(["source_id", "combined_transits", "combined_ccds", "deblended_ccds", "normalisation_method", "combination_method",
                      "is_contaminated", "has_spikes", "invalid_radial_velocity"]).to_pandas()
        del T
        for a in range(0, len(m), chunk):
            yield m.iloc[a:a + chunk].reset_index(drop=True), f[a:a + chunk], e[a:a + chunk], n[a:a + chunk]

def nccd(T):
    """Number of CCD spectra per bin. `index` lists the bins that lack some of the `combined_ccds`, `combined_ccd_in_index` their numbers
    (checked: zero exactly where the flux is NaN)."""
    idx = T["index"].combine_chunks(); val = T["combined_ccd_in_index"].combine_chunks()
    L = np.diff(idx.offsets.to_numpy())
    iv = idx.flatten().to_numpy(zero_copy_only=False); vv = val.flatten().to_numpy(zero_copy_only=False)
    out = np.repeat(T["combined_ccds"].to_numpy().astype(np.int16)[:, None], NB, 1)
    ok = iv < NB
    out[np.repeat(np.arange(len(L)), L)[ok], iv[ok]] = vv[ok]
    return out
