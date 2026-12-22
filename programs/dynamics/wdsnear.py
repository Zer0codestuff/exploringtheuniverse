"""WDS entries near a position (local copy data/wds/wdsweb_summ2.txt). near(ra, dec, rad_arcsec, pmra, pmdec) -> matching lines"""
import re, numpy as np
_L = None
def load():
    global _L, _R, _D
    if _L is None:
        _L = [l.rstrip("\n") for l in open("data/wds/wdsweb_summ2.txt", errors="replace") if re.match(r"\d{5}[+-]\d{4}", l)]; r, d = [], []
        for l in _L:
            c = l[112:130]
            try: r.append((float(c[0:2]) + float(c[2:4]) / 60 + float(c[4:9]) / 3600) * 15); s = -1 if c[9] == "-" else 1; d.append(s * (float(c[10:12]) + float(c[12:14]) / 60 + float(c[14:18]) / 3600))
            except ValueError: r.append((float(l[0:2]) + float(l[2:5]) / 600) * 15); s = -1 if l[5] == "-" else 1; d.append(s * (float(l[6:8]) + float(l[8:10]) / 60))
        _R, _D = np.array(r), np.array(d)
def near(ra, dec, rad=20, pmra=0, pmdec=0):
    load(); ra = ra - 17.5 * pmra / 3.6e6 / np.cos(np.radians(dec)); dec = dec - 17.5 * pmdec / 3.6e6; s = np.hypot((_R - ra) * np.cos(np.radians(dec)), _D - dec) * 3600; return [(round(float(s[i]), 1), _L[i][:112]) for i in np.where(s < rad)[0]]
