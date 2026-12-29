"""Search the public Zenodo records (read only) for earlier work on our stars and topics; metadata and small text files go to data/lensing/zen/. usage: zen.py query ... | zen.py -id 123 ..."""
import sys, os, re, json, time, html, requests; Z = "data/lensing/zen/"; os.makedirs(Z, exist_ok=True)
def get(u, **k):
    for i in range(6):
        r = requests.get(u, timeout=90, **k)
        if r.status_code != 429: return r
        time.sleep(20 * (i + 1))
    return r
def show(h, long=0):
    m = h["metadata"]; t = re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", html.unescape(m.get("description", "")))); print(h["id"], h["created"][:10], m.get("version", ""), "|", "; ".join(c["name"] for c in m["creators"])[:60], "|", m["title"][:170], "| files", [(f["key"][:50], f["size"] // 1000) for f in h.get("files", [])][:8]); json.dump(h, open(f"{Z}{h['id']}.json", "w"))
    if long: print("    ", t[:long])
if sys.argv[1] == "-id":
    for i in sys.argv[2:]:
        h = get(f"https://zenodo.org/api/records/{i}").json(); show(h, 1500); time.sleep(1.2); v = get(f"https://zenodo.org/api/records/{i}/versions", params=dict(size=20)).json()
        for x in v.get("hits", {}).get("hits", []): print("     version", x["id"], x["created"][:10], x["metadata"].get("version", ""), x["metadata"]["title"][:90])
        time.sleep(1.2)
else:
    for q in sys.argv[1:]:
        r = get("https://zenodo.org/api/records", params=dict(q=q, sort="newest", size=25)); j = r.json() if r.ok else {}; print(f"\n### {q}: {j.get('hits', {}).get('total', r.status_code)}")
        for h in j.get("hits", {}).get("hits", []): show(h)
        time.sleep(1.5)
