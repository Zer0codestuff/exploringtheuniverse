"""Shared: ecliptic node of states, list of the unmatched movers."""
import numpy as np,pandas as pd; D='data/solarsystem/unk/'
def node(Y):
    o=np.radians(84381.448/3600); h=np.cross(Y[:,:3],Y[:,3:]); h=np.c_[h[:,0],np.cos(o)*h[:,1]+np.sin(o)*h[:,2],-np.sin(o)*h[:,1]+np.cos(o)*h[:,2]]; return np.degrees(np.arctan2(h[:,0],-h[:,1]))%360
def ids58(): c=pd.read_csv(D+'census.csv').set_index('source_id'); com={-4164632357,-4161343285,-4172281477,-4171251926}; return [s for s in c.index[c.cls.str.startswith('real')&~c.A&~c.B] if s not in com]
