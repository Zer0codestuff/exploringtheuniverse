# does the ratio depend on the assumed companion masses? reweight injections in iM2
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/clusters/src"); import compare as C
c,f=C.load()
def R(d,wt):
    D=d[d.kind=="data"]; I=d[d.kind=="inj"]; w=wt(I.iM2); return D.det.sum(), (w*I.det).sum()/w.sum()*3*len(D)
for n,w in (("flat",lambda m:0*m+1),("only 0.5-0.6 (white dwarfs)",lambda m:m.between(.5,.6)*1.),("low: m^-1.3",lambda m:m**-1.3),("only 0.1-0.3",lambda m:(m<.3)*1.),("only 0.6-0.8",lambda m:(m>.6)*1.)):
    a,b=R(f,w),R(c,w); print(n,"field %.2f clusters %.2f ratio %.2f"%(100*a[0]/a[1],100*b[0]/b[1],a[0]/a[1]/(b[0]/b[1])))
a,b=R(f,lambda m:(m<.3)*1.),R(c,lambda m:(m>.6)*1.); print("extreme: field all 0.1-0.3, clusters all 0.6-0.8", a[0]/a[1]/(b[0]/b[1])); a,b=R(f,lambda m:(m>.6)*1.),R(c,lambda m:(m<.3)*1.); print("extreme: field all 0.6-0.8, clusters all 0.1-0.3", a[0]/a[1]/(b[0]/b[1]))
for d,n in ((f,"field"),(c,"cl")): x=d[(d.kind=="data")&d.det&(d.P<4.5)].A; print(n,len(x),np.round(np.quantile(x,[.1,.25,.5,.75,.9]),2))
from scipy.stats import ks_2samp; print(ks_2samp(f[(f.kind=="data")&f.det&(f.P<4.5)].A,c[(c.kind=="data")&c.det&(c.P<4.5)].A))
