"""Fetch the files of given Zenodo records (up to 30 MB each) and list our star numbers found in them.
Files are data only: archives are read in memory, nothing is executed."""
import io, json, re, subprocess, sys, time, urllib.request, zipfile, gzip
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
R = Path(__file__).resolve().parents[2] / "data/lensing/zen"
IDS = [s.encode() for s in (R / "ids.txt").read_text().split()]

def get(u, n=4):
    for k in range(n):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "research-client"}), timeout=90).read()
        except Exception as e:
            err = e; time.sleep(8 * (k + 1))
    raise err

def texts(name, b, depth=0):
    if name.lower().endswith(".pdf"):
        p = subprocess.run(["pdftotext", "-layout", "-", "-"], input=b, capture_output=True); yield name, p.stdout
    elif zipfile.is_zipfile(io.BytesIO(b)) and depth < 3:
        z = zipfile.ZipFile(io.BytesIO(b))
        for i in z.infolist():
            if i.file_size < 3e8 and not i.is_dir():
                yield from texts(name + "!" + i.filename, z.read(i), depth + 1)
    elif name.endswith(".gz"):
        yield name, gzip.decompress(b)
    else:
        yield name, b

def rec(i):
    out = []
    try: d = json.loads(get(f"https://zenodo.org/api/records/{i}"))
    except Exception as e: return [f"{i} FAILED {e}"]
    (R / f"{i}.json").write_text(json.dumps(d))
    out.append(f"== {i} {d['created'][:16]} {d['metadata']['creators'][0]['name']} | {d['metadata']['title'][:120]}")
    for f in d["files"]:
        p = R / "files" / f"{i}__{f['key'].replace('/', '_')}"
        if f["size"] > 3e7: out.append(f"   skipped {f['key']} {f['size']}"); continue
        try:
            if not p.exists() or p.stat().st_size != f["size"]:
                p.write_bytes(get(f"https://zenodo.org/api/records/{i}/files/{quote(f['key'])}/content"))
            for n, t in texts(f["key"], p.read_bytes()):
                for s in IDS:
                    if s in t:
                        k = t.find(s); out.append(f"   HIT {s.decode()} in {n}: " + re.sub(r"\s+", " ", t[max(0, k-60):k+240].decode("utf8", "replace")))
        except Exception as e: out.append(f"   {f['key']}: {e}")
    return out

if __name__ == "__main__":
    with ThreadPoolExecutor(2) as ex:
        for o in ex.map(rec, sys.argv[1:]): print("\n".join(o), flush=True)
