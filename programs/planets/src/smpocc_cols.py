"""The 'clean' flag of the ultracool sample exactly as in smpocc.py."""
def clean_ucd(b):
    import os; os.environ.setdefault('SMP', 'ucd'); from ucdbase import cat, pd, O
    g = cat(); L = pd.read_parquet(O + 'ucd_lum.parquet'); b = b.copy(); b['core'] = b.sid.map(g.core); b = b[b.core.fillna(False).astype(bool)]; b['clean'] = (~b.sid.map(L.twin).astype(bool)) & b.sid.map(L.tested).astype(bool); return b
