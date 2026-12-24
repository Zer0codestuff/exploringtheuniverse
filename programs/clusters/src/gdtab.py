"""model streams through the data fit -> clump_models.csv of the node"""
import json, glob, pandas as pd
R = []
for d, c in (("sim", 20000), ("sim_light", 5000)):
    for f in glob.glob("data/clusters/r10/abc_%s_[0-9]*.jsonl" % d):
        for l in open(f):
            r = json.loads(l)
            if "thin_V" in r: R.append((c, r["f"][1:5], "whole", r["fs"], r["comp"], r["thin_V"][0], r["thin_across0"][0], r["wide_V"][0], r["wide_across"][0], r["thin_width"][0]))
    for f in glob.glob("data/clusters/r10/abc3_%s_[0-9]*.jsonl" % d):
        for l in open(f):
            r = json.loads(l)
            for p, w in zip((-60, -40, -20), r["w"]):
                if w: R.append((c, r["f"][1:5], "20 degrees", r["fs"], r["comp"], w[0], w[1], None, None, w[3]))
pd.DataFrame(R, columns="cluster_msun stream part clump_share compactness V across wide_V wide_across thin_width".split()).drop_duplicates().round(3).to_csv("nodes/star-stream-gd1-calm-sideways/clump_models.csv", index=False); print(len(R))
