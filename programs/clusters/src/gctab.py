"""Cluster table (Baumgardt catalogue, 2023+ version) as a DataFrame, distances in kpc, angles in deg."""
import os, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
D = os.path.join(ROOT, "data", "clusters")
C1 = ["name","ra","dec","D","eD","Rgc","eRgc","NRV","NPM","M","eM","V","eV","ML","eML","rc","rhl","rhm","rt","lrhoc","lrhoh","lsigc",
      "lsigh","lTrh","lMini","Tdiss","Mlow","Mhigh","MF","eMF","sig0","vesc","etac","etah","Arot","eArot","Prot"]
C2 = ["name","ra","dec","l","b","D","eD","Rgc","rv","erv","pmra","epmra","pmdec","epmdec","corr"]
def load():
    a = pd.read_csv(f"{D}/combined_table.txt", sep=r"\s+", comment="#", names=C1, usecols=range(len(C1)))
    b = pd.read_csv(f"{D}/orbits_table.txt", sep=r"\s+", comment="#", names=C2, usecols=range(len(C2)))
    return a.merge(b[["name","l","b","rv","erv","pmra","pmdec"]], on="name").reset_index(drop=True)
