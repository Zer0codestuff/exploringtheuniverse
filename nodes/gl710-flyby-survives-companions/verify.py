"""Re-derive the Gl 710 numbers from raw Gaia DR4 epochs, the Hipparcos 1991 position and the DR4 field. About 2 minutes. Needs numpy, scipy, pandas, pyarrow, numba, requests, datafusion."""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); os.chdir(H); sys.path[:0] = [H + "/programs/dynamics", H]; os.makedirs(H + "/cache/tap", exist_ok=True)
import gdr4.tap as tp; tp.CACHE = H + "/cache/tap"
import runpy, cdnraw
cdnraw.fetch([4270814637616488064], 1)
sys.argv = ["gl710.py"]; runpy.run_path("programs/dynamics/gl710.py", run_name="__main__")
sys.argv = ["gl710_field.py", "near"]; runpy.run_path("programs/dynamics/gl710_field.py", run_name="__main__")
