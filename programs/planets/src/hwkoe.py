"""Koester DA spectra (SVO, koester2) for 8.0 <= log g <= 9.5, 11000 to 26000 K, 3500 to 10000 A -> data/planets/hwd/koester.npz"""
import re, time, requests, numpy as np; from concurrent.futures import ThreadPoolExecutor
x = open('data/planets/hwd/koester/list.xml').read(); T = re.findall(r'<TR>\s*<TD>(\d+)</TD><TD>([\d.]+)</TD>.*?(https://svo2[^\]]*)\]\]', x, re.S); print(len(T)); W = np.arange(3500, 10000, 1.)
def get(a):
    for k in range(6):
        try:
            t = requests.get(a[2], timeout=60).text; v = np.array(re.findall(r'<TD>([\d.eE+-]+)</TD>\s*<TD>([\d.eE+-]+)</TD>', t), float)
            if len(v) > 300: return float(a[0]), float(a[1]), np.interp(W, v[:, 0], v[:, 1])
        except Exception: pass
        time.sleep(2 * 2 ** k)
    return None
with ThreadPoolExecutor(3) as p: R = [r for r in p.map(get, T) if r]
print(len(R)); np.savez('data/planets/hwd/koester.npz', T=[r[0] for r in R], g=[r[1] for r in R], f=np.array([r[2] for r in R]), W=W)
