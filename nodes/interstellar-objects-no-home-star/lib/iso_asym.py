"""Inbound barycentric asymptotes of the interstellar objects from JPL Horizons state vectors (solar-system barycentre, ICRF) before the planets act, continued as a two-body hyperbola about the total mass."""
import requests, re, numpy as np
GM = 2.9591220828559e-4 * 1.00134  # AU^3/day^2, Sun + planets
def vec(des, t):
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=dict(format="text", COMMAND=f"'DES={des};CAP;NOFRAG'" if des[-1] != "I" or des == "2I" else f"'DES={des};'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS", CENTER="'500@0'", START_TIME=f"'{t}-01-01'", STOP_TIME=f"'{t}-01-02'", STEP_SIZE="'1 d'", REF_PLANE="FRAME", OUT_UNITS="AU-D", VEC_TABLE="2", CSV_FORMAT="YES"), timeout=60).text
    m = re.search(r"\$\$SOE(.*?)\$\$EOE", r, re.S)
    if not m: return None, r[-600:]
    x = [float(a) for a in m[1].strip().split("\n")[0].split(",")[2:8]]; return np.array(x), ""
def asym(x):
    r, v = x[:3], x[3:]; vinf = np.sqrt(v @ v - 2 * GM / np.linalg.norm(r)); h = np.cross(r, v); ev = np.cross(v, h) / GM - r / np.linalg.norm(r); e = np.linalg.norm(ev); P = ev / e; Q = np.cross(h / np.linalg.norm(h), P); cf = -1 / e; sf = -np.sqrt(1 - cf * cf)
    f = cf * P + sf * Q; return vinf * 1731.456837, -f * -1 if False else f  # f = direction the object came from (true anomaly -> -acos(-1/e))
if __name__ == "__main__":
    for d in ("1I", "2I", "3I", "4I"):
        for t in (1650, 1800, 1900):
            x, err = vec(d, t)
            if x is None: print(d, t, err.replace("\n", " ")[-250:]); continue
            v, u = asym(x); print(d, t, "r %.0f AU vinf %.4f km/s from RA %.4f Dec %.4f" % (np.linalg.norm(x[:3]), v, np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2]))))
