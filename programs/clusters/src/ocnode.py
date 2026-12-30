"""Round 11: tables of the node open-cluster-tails-cannot-decide-gravity from data/clusters/r12 (null/, null5/, cen_*.json, open_*.json)"""
import sys, json, os; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocsky as S, ocnb as B, ocopen as Z, numpy as np, pandas as pd
O = "data/clusters/r12/"; N = "nodes/open-cluster-tails-cannot-decide-gravity/"; D0 = occ.catalogue(); _a = sys.argv; sys.argv = ["x"]; from ocnull import boot, HP, H; T8 = {}; C1, C2, C3, C4 = [], [], [], []; OP = {**json.load(open(O + "open_0.json")), **json.load(open(O + "open_1.json"))}; PUB = dict(Hyades="162/64", Praesepe="87/140", ComaBer="133/111", NGC752="56/43")
for n in S.NAMES:
    R = json.load(open(O + "null/%s.json" % n)); E = json.load(open(O + "cen_%s.json" % n)); c, v, ec, ev = boot(D0, n); ch, vh = B.cat(n); vh = vh / occ.KM; T = occ.tube(n, "newton", "c"); T8[n] = dict(W=np.round(T["W"], 5).tolist(), s=np.round(T["s"], 3).tolist()); h = c - B.SX; dist = np.linalg.norm(h); b = np.arcsin(h[2] / dist); los = h / dist; vl = occ.axes(c, v) @ v; own = B.CL[n][0]
    F5 = json.load(open(O + "null5/%s.json" % n)); q = R["real"]; C1.append(dict(cluster=n, name=own, MG_limit=Z.ML[n], comp_lead=R["C"][0], comp_trail=R["C"][1], dD=R["dD"], cx=c[0], cy=c[1], cz=c[2], vx=v[0], vy=v[1], vz=v[2], hx=ch[0], hy=ch[1], hz=ch[2], hvx=vh[0], hvy=vh[1], hvz=vh[2], **{"%s_%s_%s" % (m, w, s): q[m][w][i] for m in ("main", "mask", "volume") for w in "NF" for i, s in enumerate(("lead", "trail"))}, theirs_N_lead=E["realhr"][0], theirs_N_trail=E["realhr"][1], theirs_F_lead=E["realhr"][2], theirs_F_trail=E["realhr"][3], sky_lead=F5["real"][0][0], sky_trail=F5["real"][0][1], sky_mask_lead=F5["real"][2][0], sky_mask_trail=F5["real"][2][1], even_mine=json.dumps(E["own"]), even_theirs=json.dumps(E["hr"]), draws=json.dumps(E["draws"])))
    y = np.linspace(-190, 190, 20); W = T["H"](y) @ T["W"]
    for kind, seed, L in (("null", sum(map(ord, n)), R["fakes"]), ("sky", 42, F5["fakes"])):                           # the same random numbers as in ocnull.py and oc5d.py give the places again
        rng = np.random.default_rng(seed); i = 0; t = 0
        while i < len(L) and t < 400:
            t += 1; l = rng.uniform(0, 2 * np.pi); cb, sb, r = np.cos(b), np.sin(b), dist
            if dist < 100: sb = rng.uniform(-1, 1); cb = np.sqrt(1 - sb * sb); r = 150
            cc = B.SX + r * np.array([cb * np.cos(l), cb * np.sin(l), sb])
            if np.linalg.norm(cc - c) < 100: continue
            A1 = occ.axes(cc, np.array([0., 220, 0])); tail = np.stack([W[:, 0], y, W[:, 1]], 1) @ A1 + cc
            if np.linalg.norm(tail - B.SX, axis=1).max() > 590: continue
            f = L[i]; i += 1; vv = vl @ A1; base = dict(cluster=n, cx=cc[0], cy=cc[1], cz=cc[2], vx=vv[0], vy=vv[1], vz=vv[2])
            if kind == "null":
                assert abs(np.degrees(l) - f["l"]) < 1e-6; rng.normal(0, 1, 3); rng.normal(); rng.normal(0, 1, 3); rng.normal(); C2.append(dict(**base, dD=f["dD"], **{"%s_%s_%s" % (m, w, s): f[m][w][k] for m in ("main", "mask", "volume") for w in "NF" for k, s in enumerate(("lead", "trail"))}, even_lead=f["inj"][0] / R["tot"], even_trail=f["inj"][1] / R["tot"]))
            else: C3.append(dict(**base, sky_lead=f[0][0], sky_trail=f[0][1], sky_mask_lead=f[2][0], sky_mask_trail=f[2][1]))
    P = T["P"]; M = S.mg(P[:, 6]); rr = np.linalg.norm(P[:, :3], axis=1); k = (M < Z.ML[n]) & (rr > 50) & (rr < 200); C4.append(dict(cluster=n, model_lead=int((k & (P[:, 1] > 0)).sum()), model_trail=int((k & (P[:, 1] < 0)).sum())))
r = lambda L: pd.DataFrame(L); f = "%.6g"; r(C1).merge(r(C4)).to_csv(N + "clusters.csv", index=False, float_format="%.8g"); r(C2).to_csv(N + "fake_places.csv", index=False, float_format="%.8g"); r(C3).to_csv(N + "fake_places_sky.csv", index=False, float_format="%.8g"); json.dump(T8, open(N + "tubes.json", "w")); o = pd.DataFrame(HP, columns=["x", "y", "z"]).round(2); o.insert(0, "name", H.Name.values); o.to_csv(N + "other_clusters.csv", index=False)
Q = []
for law in ("newton", "mond"):
    import glob
    for n in S.NAMES:
        for g in sorted(glob.glob(O + "nb/%sc_%s_*.npz" % (n, law))): z = np.load(g); A = occ.axes(z["c"], z["vc"]); x = (z["x"] - z["c"]) @ A.T; R = np.linalg.norm(x, axis=1); k = (R > 50) & (R < 200); Q.append(dict(cluster=n, law=law, lead=int((k & (x[:, 1] > 0)).sum()), trail=int((k & (x[:, 1] < 0)).sum())))
r(Q).to_csv(N + "model_runs.csv", index=False); q = r(Q); q["ln"] = np.log(q.lead / q.trail); q["e2"] = 1 / q.lead + 1 / q.trail; print(q.groupby("law").agg(n=("ln", "size"), mean=("ln", "mean"), sd=("ln", "std"), counting=("e2", lambda x: np.sqrt(x.mean())))); print("rows", len(C2), len(C3))
