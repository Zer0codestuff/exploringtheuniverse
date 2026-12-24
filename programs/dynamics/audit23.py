"""Audit of laser-lines-250-million-stars: single visits of the unexplained star against CCD, field of view and row, and the same instrument wavelength in stars seen in the same way"""
import sys,io,zipfile,numpy as np,pandas as pd
N='nodes/laser-lines-250-million-stars/';sys.path.insert(0,N+'lib');import visits as V,spec as L
I=5266564936456656128
z=zipfile.ZipFile(io.BytesIO(V.get("https://gea.esac.esa.int/data-server/data",data=dict(ID=str(I),RETRIEVAL_TYPE="EPOCH_SPECTRUM_RVS",DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",RELEASE="Gaia DR4",USE_ZIP_ALWAYS="true"))))
d=pd.concat([pd.read_csv(z.open(n),low_memory=False) for n in z.namelist() if n.endswith('.csv')]);print(d.shape);print({c:(str(d[c].iloc[0])[:40]) for c in d.columns});d.to_parquet('data/dynamics/laser_ep.parquet')
