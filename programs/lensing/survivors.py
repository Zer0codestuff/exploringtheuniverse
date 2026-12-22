"""All follow-up tests for every survivor of the final filter, one star at a time: survivors.py [source_id ...]
Without ids: stars of data/lensing/forecast_real.parquet, best light-curve gain first. Steps: vimtest (brightening neighbour), robust (visits left out, best orbit of any period), nestA mode 1 (posterior), win_get + win_fit (raw windows, 60 matched reference stars), dark (ordinary star against dark lens), mimic (lens shape against slow variability).
Output data/lensing/surv/<source_id>.txt and one line per star in data/lensing/surv/summary.csv. Everything already on disk is reused."""
import sys, os, re, subprocess, time; sys.path[:0] = [".", "programs/lensing"]
import numpy as np, pandas as pd
from gdr4 import tap
P = [sys.executable, "-W", "ignore"]; O = "data/lensing/surv"; os.makedirs(O, exist_ok=True)
def run(log, script, *a):
    t = time.time(); r = subprocess.run(P + ["programs/lensing/" + script, *map(str, a)], capture_output=True, text=True, timeout=5400); s = r.stdout + ("" if r.returncode == 0 else "FAILED " + r.stderr[-400:]); log.write(f"\n=== {script} {' '.join(map(str, a))} ({time.time() - t:.0f} s)\n{s}"); log.flush(); return s
def one(sid):
    g = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp AS col,parallax,parallax_error FROM gaiadr4.gaia_source WHERE source_id={sid}").iloc[0]; a = tap.tap(f"SELECT source_id,ag_gspphot FROM gaiadr4.ap_xp WHERE source_id={sid}"); AG = float(a.ag_gspphot.iloc[0]) if len(a) and pd.notna(a.ag_gspphot.iloc[0]) else 0.; px = max(float(g.parallax), .1); f = f"data/ogle/nest/A{sid}_1.parquet"; out = dict(source_id=sid, G=g.gm, plx=g.parallax, AG=AG)
    with open(f"{O}/{sid}.txt", "w") as log:
        run(log, "vimtest.py", sid); run(log, "robust.py", sid)
        if not os.path.exists(f): run(log, "nestA.py", sid, 1)
        d = pd.read_parquet(f); ph = np.arctan2(d.pE, d.pN); mu = np.median(np.c_[-np.sin(ph) * d.mu, -np.cos(ph) * d.mu], 0); t0 = d.t0.median(); out |= dict(M=d.M.median(), M16=d.M.quantile(.16), M84=d.M.quantile(.84), muE=mu[0], muN=mu[1], t0=t0)
        if not os.path.exists(w := f"data/lensing/win/ref_{sid}.csv") or len(pd.read_csv(w)) < 15: run(log, "win_get.py", sid, 60)
        s = run(log, "win_fit.py", sid, *mu.round(2), round(t0, 3)); m = re.search(r"f\(1-f\) = (\S+) \+- .*?scatter \(68%\) (\S+?),", s); out |= dict(f=float(m[1]), ef=float(m[2])) if m else {}
        m = re.search(r"= (\S+) \+- (\S+) \(formal\)", s); infl = max(1., out["ef"] / float(m[2])) if m and "ef" in out else 1.; s = run(log, "dark.py", sid, round(g.gm, 3), AG, round(infl, 2), round(px, 3)); m = re.search(r"evidence MS/dark (\S+)", s); out |= dict(ms_dark=float(m[1])) if m else {}; m = re.search(r"< (\S+) \(95%\)", s); out |= dict(f95=float(m[1])) if m else {}
        import mimic; q = pd.read_parquet("data/lensing/forecast_real.parquet").set_index("source_id"); out |= {k: v for k, v in mimic.shape(sid, 1, *q.loc[sid, ["t0", "tE", "u0"]]).items() if k != "e"} if sid in q.index else {}
        log.write("\n" + str(out) + "\n")
    return out
if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[1:]] or pd.read_parquet("data/lensing/forecast_real.parquet").sort_values("gain", ascending=False).source_id.astype("int64").tolist(); R = []
    for s in ids:
        t = time.time()
        try: R.append(one(s))
        except Exception as e: R.append(dict(source_id=s, error=repr(e)[:200]))
        print(time.strftime("%H:%M"), f"{time.time() - t:.0f} s", R[-1], flush=True); pd.DataFrame(R).to_csv(f"{O}/{'summary' if len(sys.argv) == 1 else 'test'}.csv", index=False)
