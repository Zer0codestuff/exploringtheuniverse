import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def draw(D, M, path):
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); f, a = plt.subplots(1, 2, figsize=(13, 5)); x = a[0]; b = np.logspace(np.log10(7), np.log10(400), 28)
    end = ["left", "no single visits public"]
    for sg, c, n in ((1, "#c8452f", "bright"), (-1, "#2f6fb0", "dark (control)")):
        d = D[D.sgn == sg]; x.hist(d.S1.abs(), b, histtype="step", color=c, lw=1.1, ls=":", label=f"{n}, all"); x.hist(d.S1.abs()[d.cls.isin(end)], b, histtype="stepfilled", alpha=.35, color=c, label=f"{n}, left after all tests")
    x.set_xscale("log"); x.set_yscale("log"); x.set_ylim(.6, None); x.set_xticks([7, 10, 20, 50, 100, 200, 400]); x.set_xticklabels(["7", "10", "20", "50", "100", "200", "400"]); x.minorticks_off(); x.set_xlabel("strength of the line (sigma)"); x.set_ylabel("lines"); x.legend(frameon=False, fontsize=9.5); x.set_title("Narrow lines in 250 million spectra", loc="left", fontsize=12)
    y = a[1]; m = np.sqrt(np.maximum(M.d0, 8) * M.d1); y.fill_between(m, M.kW10, M.kW90, color="#c9ced6", label="80% of the stars"); y.plot(m, M.kW50, "o-", color="#333", label="middle star"); y.set_xscale("log"); y.set_yscale("log"); y.set_xticks([10, 30, 100, 300, 800]); y.set_xticklabels(["10", "30", "100", "300", "800"]); y.minorticks_off(); y.set_yticks([1e1, 1e2, 1e3, 1e4, 1e5]); y.set_yticklabels(["10 kW", "100 kW", "1 MW", "10 MW", "100 MW"])
    y.set_xlabel("distance (parsecs)"); y.set_ylabel("laser power that would be seen, 10 m mirror"); y.legend(frameon=False); y.set_title("Reach of the search", loc="left", fontsize=12); f.tight_layout(); f.savefig(path, dpi=130)
