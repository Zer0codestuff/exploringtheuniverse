"""Zenodo full-text search for every alias of our stars and quasars: number of records and their titles."""
import json, sys, time, urllib.parse, urllib.request
def q(s):
    u = "https://zenodo.org/api/records?" + urllib.parse.urlencode(dict(q=s, sort="newest", size=12))
    for k in range(5):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "research-client"}), timeout=40).read())["hits"]
        except Exception: time.sleep(6 * (k + 1))
    return None
for s in sys.argv[1:]:
    h = q(s)
    if h is None: print(s, "FAILED"); continue
    print("##", s, h["total"], flush=True)
    for x in h["hits"][:12]:
        if x["created"] > "2026-12-01": print("  ", x["id"], x["created"][:10], x["metadata"]["creators"][0]["name"][:24], "|", x["metadata"]["title"][:110])
    time.sleep(1.2)
