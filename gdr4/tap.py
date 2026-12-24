"""Gaia archive TAP with retries. Results come back as pandas DataFrames.

tap(q)            synchronous, for small results
tap_async(q)      asynchronous job, for large results (up to 3M rows)
Both cache on disk by query hash; pass cache=False to refresh.
"""
import hashlib, io, os, re, time
import pandas as pd, requests

BASE = "https://gea.esac.esa.int/tap-server/tap"
CACHE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "cache", "tap")
os.makedirs(CACHE, exist_ok=True)


def _path(q):
    return os.path.join(CACHE, hashlib.sha1(" ".join(q.split()).encode()).hexdigest()[:20] + ".parquet")


def _note(p, q):
    """Keep the query text next to the cached result."""
    with open(p[:-8] + ".sql", "w") as f:
        f.write(q)


def _parse(content):
    head = content[:400].lstrip().lower()
    if head.startswith(b"<"):
        msg = re.sub(rb"<[^>]+>", b" ", content)
        raise RuntimeError(" ".join(msg.decode(errors="replace").split())[-800:])
    return pd.read_csv(io.BytesIO(content), low_memory=False)


def tap(q, cache=True, timeout=180, retries=4):
    """The synchronous service cuts at 50,000 rows without a message: such a result is fetched again with tap_async."""
    d = _tap(q, cache, timeout, retries)
    if len(d) == 50000 and not re.search(r"\btop\s+50000\b", q, re.I):
        print("[tap] 50,000 rows, cut by the server: fetching the full result with tap_async", flush=True)
        d = tap_async(q, cache=cache)
    return d


def _tap(q, cache, timeout, retries):
    p = _path(q)
    if cache and os.path.exists(p):
        return pd.read_parquet(p)
    for k in range(retries):
        try:
            r = requests.post(BASE + "/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=timeout)
            if r.status_code >= 500 and (b"<" not in r.content[:50] or b"overloaded" in r.content):
                raise requests.ConnectionError(r.status_code)
            df = _parse(r.content)
            df.to_parquet(p); _note(p, q)
            return df
        except (requests.ConnectionError, requests.Timeout) as e:
            err = e
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"TAP failed: {err}")


def tap_async(q, cache=True, poll=5, maxwait=5400, verbose=True):
    p = _path(q)
    if cache and os.path.exists(p):
        d = pd.read_parquet(p)
        if len(d) != 50000:                     # exactly 50000 rows: truncated by the server default before MAXREC was set
            return d
    r = requests.post(BASE + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", MAXREC="3000000", QUERY=q),
                      timeout=120, allow_redirects=False)
    url = r.headers.get("location")
    if not url:
        raise RuntimeError("no async job: " + r.text[:400])
    t0 = time.time()
    while time.time() - t0 < maxwait:
        try:
            ph = requests.get(url + "/phase", timeout=60).text.strip()
        except requests.RequestException:
            ph = "?"
        if ph == "COMPLETED":
            break
        if ph in ("ERROR", "ABORTED"):
            raise RuntimeError(ph + " " + re.sub(r"<[^>]+>", " ", requests.get(url + "/error", timeout=60).text)[:800])
        time.sleep(poll)
    else:
        raise RuntimeError("async timeout " + url)
    for k in range(4):
        try:
            c = requests.get(url + "/results/result", timeout=1800).content
            break
        except requests.RequestException:
            time.sleep(10)
    df = _parse(c)
    df.to_parquet(p); _note(p, q)
    if verbose:
        print(f"[tap_async] {len(df)} rows in {time.time()-t0:.0f}s", flush=True)
    return df
