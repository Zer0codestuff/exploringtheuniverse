import sys; sys.path[:0] = ['.']; from gdr4 import epochs
for p in ('EPOCH_PARAMETERS_RVS_SINGLE', 'EPOCH_ASTROMETRY', 'EPOCH_PHOTOMETRY', 'EPOCH_IMAGE', 'EPOCH_SPECTRUM_RVS'):
    try: d = epochs.fetch([4404112795931977984], p); print(p, type(d), [ (len(v), list(v.columns)) if hasattr(v, 'columns') else v for v in (d.values() if isinstance(d, dict) else [d])][:1], flush=True)
    except Exception as e: print(p, repr(e)[:200], flush=True)
print('GET DONE')
