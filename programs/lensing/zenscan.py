"""Second look, offline: all our numbers and quasar names in every file already fetched from Zenodo."""
import re, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); import zenget as Z
NAMES = [b"1528+3637", b"152846", b"1600+3448", b"160037.5", b"0111+1713", b"011114.4", b"1433+1418", b"143313.0", b"2109+0656", b"210947.0", b"0127-3037", b"012749.0", b"2226-0118", b"222634.2", b"0002-0345", b"0002-0343", b"000252.6", b"1201+5230", b"120119.0", b"195837.1", b"140509.4", b"191306.3", b"200258.8"]
def one(p):
    out = []
    if ".tmp" in p.name: return out
    try:
        for n, t in Z.texts(p.name, p.read_bytes()):
            for s in Z.IDS + NAMES:
                if s in t:
                    k = t.find(s); out.append(f"{s.decode()} | {p.name[:60]} | {n[-60:]} | " + re.sub(r"\s+", " ", t[max(0, k-50):k+90].decode("utf8", "replace")))
    except Exception as e: out.append(f"ERR {p.name[:80]} {str(e)[:60]}")
    return out
if __name__ == "__main__":
    fs = sorted((Z.R / "files").iterdir(), key=lambda p: -p.stat().st_size)
    with ProcessPoolExecutor(3) as ex:
        for o in ex.map(one, fs):
            for l in o: print(l)
    print(len(fs), "files")
