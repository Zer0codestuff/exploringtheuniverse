"""Download the public KMTNet pySIS I-band light curves of matched events, one connection. kmt_get.py ev [ev ...] | all"""
import os, re, sys, time, urllib.request, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); B = "https://kmtnet.kasi.re.kr/ulens/event"
def get(u): return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=60).read()
def event(k):
    d = f"{R}/data/kmt/lc/{k}"; y = k[4:8]; 
    if os.path.exists(d): return
    p = get(f"{B}/{y}/view.php?event={k}").decode("latin1"); os.makedirs(d + ".tmp", exist_ok=True)
    for h in sorted(set(re.findall(r"href=(data/\S+?_I\.pysis)>", p))): open(f"{d}.tmp/{os.path.basename(h)}", "wb").write(get(f"{B}/{y}/{h}"))
    os.rename(d + ".tmp", d)
m = pd.read_parquet(R + "/data/kmt/match.parquet"); K = m.kmt.tolist() if sys.argv[1:] == ["all"] else m.kmt[m.ev.isin(sys.argv[1:])].tolist() + [a for a in sys.argv[1:] if a.startswith("KMT")]
if sys.argv[1:] == ["all"]: T = pd.read_parquet(R + "/data/ogle/targets.parquet").set_index("ev").sthE; m["o"] = m.ev.map(T); K = m.sort_values("o").kmt.tolist()
for i, k in enumerate(K):
    try: event(k)
    except Exception as e: print(k, repr(e)[:100], flush=True)
    if i % 50 == 0: print(time.strftime("%T"), i, len(K), flush=True)
