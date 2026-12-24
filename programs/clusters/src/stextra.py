"""Round 10: extra C-19 model streams (added after opening): old cluster (11 Gyr), light and old dwarfs, heavier old cluster, old clusters with 1 or 3 percent of the halo in clumps. stextra.py k n"""
import sys; k, n = int(sys.argv[1]), int(sys.argv[2]); sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import stsim as M
for j, (i, c) in enumerate((i, c) for i in range(12) for c in list(M.CASE)[5:]):
    if j % n == k: M.make("C-19", c, i); print(c, i, flush=True)
