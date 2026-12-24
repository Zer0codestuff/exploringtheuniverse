"""Round 9b: gdvfit over floors and shares of pairs, short table. gdvgrid.py"""
import sys, re; sys.path.insert(0, "programs/clusters/src"); src = open("programs/clusters/src/gdvfit.py").read()
J = [(fl, fb, "all") for fl, fb in ((.5, .06), (1., .06), (1.36, .06), (2.2, .06), (1., .12), (1.65, .12), (1.65, .03))] + [(1., .06, "middle"), (1.36, .06, "middle"), (1.65, .12, "middle")]
src = src.replace("base = F.lnL;", "base = F.lnL; J = %r;" % J); src = re.sub(r"jobs = \[.*?\]\n", "jobs = J\n", src, count=1, flags=re.S)
src = src.replace('S["thin_V"], S["thin_across0"], S["wide_V"], S["wide_across"])', '*["%.2f (%.2f %.2f; %.2f %.2f)" % tuple(S[q]) for q in ("thin_V", "thin_across0", "wide_V", "wide_across")])')
sys.argv = ["x", "0", "1"]; exec(src)
