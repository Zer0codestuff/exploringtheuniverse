"""Predicted luminous-lens events during DR4 (Kluter et al. 2020, table 1): fetch epochs of the background sources."""
import sys, os, re, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, R); os.chdir(R)
def table():
    L = open('data/papers/1911.02584.txt').read().split('\n'); a = [i for i, l in enumerate(L) if 'Table 1: Estimated' in l][0]; b = [i for i, l in enumerate(L) if 'Table 3: Estimated' in l][0]; r = []
    for l in L[a:b]:
        m = re.match(r'\s*(\d+)\s+(.+?)\s+(\d{16,19})\s+(\d{16,19})(\S?)\s+([\d.]+)\s+([\d.]+)\s+(.*)', l) or re.match(r'\s*(\d+)()\s+(\d{16,19})\s+(\d{16,19})(\S?)\s+([\d.]+)\s+([\d.]+)\s+(.*)', l)
        if m: r.append((int(m[1]), m[2].strip(), int(m[3]), int(m[4]), m[5] == '∗', float(m[6]), float(m[7])))
    return pd.DataFrame(r, columns="n name lens source posonly tca m".split())
if __name__ == "__main__":
    from gdr4 import epochs
    t = table(); t = t[t.tca < 2020.6]; print(len(t))
    for k in range(0, len(t), 8):
        try: d = epochs.fetch(t.source.values[k:k + 8], "EPOCH_ASTROMETRY", retries=6); print({i: len(v) for i, v in d.items()}, flush=True)
        except Exception as e: print("fail", k, repr(e)[:200], flush=True)
