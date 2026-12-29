"""Every Zenodo record of December 2026 on lensing, black holes or close quasars with Gaia: fetch its small files and look for our star numbers inside (read only, archives are read in memory, never unpacked)."""
import sys, os, re, io, json, time, zipfile, subprocess, requests; sys.argv = ["zen", *sys.argv[1:]]
Z = "data/lensing/zen/"; F = Z + "files/"; os.makedirs(F, exist_ok=True)
def get(u, **k):
    for i in range(7):
        try: r = requests.get(u, timeout=180, **k)
        except requests.RequestException: time.sleep(15); continue
        if r.status_code != 429: return r
        time.sleep(25 * (i + 1))
D = " AND created:[2026-12-01 TO 2026-12-31]"; QS = ['microlensing', '"Gaia DR4" AND lens', '"Gaia DR4" AND lensing', '"Gaia DR4" AND "black hole"', '"Gaia DR4" AND "dark lens"', '"Gaia DR4" AND quasar', 'quasar AND pair', 'quasar AND lens', '"dual quasar" OR "dual AGN" OR "double quasar"', '"Gaia DR4" AND brightening', '"Gaia DR4" AND outburst', '"Gaia DR4" AND astrometric AND epoch', '"primordial black hole" OR "dark matter" AND Gaia', '"gravitational lens"', '"millilensing" OR "milli-lensing"', '"quasar" AND "Gaia"']
H = json.load(open(Z + "all.json")) if os.path.exists(Z + "all.json") else {}
for q in ([] if H else QS):
    n = 0
    for p in range(1, 9):
        for t in range(6):
            try: j = get("https://zenodo.org/api/records", params=dict(q=f"({q})" + D, sort="newest", size=25, page=p)).json(); break
            except ValueError: time.sleep(20); j = {}
        h = j.get("hits", {}).get("hits", []); n += len(h); H.update({x["id"]: x for x in h}); time.sleep(1.5)
        if len(h) < 25: break
    print(q, n, "total", len(H), flush=True)
json.dump(H, open(Z + "all.json", "w")); print(len(H), "records")
OK = re.compile(r"\.(csv|txt|md|json|pdf|html|tex|tsv|dat|zip|py|yaml|yml|ecsv|gz)$", re.I); tot = 0
for i, h in H.items():
    T = h["metadata"]["title"] + " " + h["metadata"].get("description", "")
    if not (re.search("DR4", T) and re.search(r"microlens|lens|black hole|brighten|outburst|quasar|dark remnant|compact", T, re.I)) or re.search(r"exoplanet|cosmolog", h["metadata"]["title"], re.I): continue
    for f in h.get("files", []):
        k, s = f["key"], f["size"]; p = f"{F}{i}__{re.sub('[^A-Za-z0-9._-]', '_', k)[:110]}"
        if not OK.search(k) or s > (25e6 if k.lower().endswith("zip") else 6e6) or os.path.exists(p) or tot > 3e9: continue
        r = get(f["links"]["self"]); time.sleep(.7)
        if r is not None and r.ok: open(p, "wb").write(r.content); tot += s
print("downloaded", round(tot / 1e6), "MB", flush=True)
