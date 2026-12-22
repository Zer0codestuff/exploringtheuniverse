"""Reader for VizieR tab-separated output"""
import pandas as pd
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f, errors="ignore") if l.strip() and l[0] != "#"]; d = pd.DataFrame(L[3:], columns=[x.strip() for x in L[0]]); return d.apply(lambda s: pd.to_numeric(s.str.strip(), errors="coerce") if pd.to_numeric(s.str.strip(), errors="coerce").notna().any() else s.str.strip())
