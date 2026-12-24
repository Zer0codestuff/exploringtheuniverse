"""Search 4: absolute magnitude from the spectrum. Regression of M_G on the 52 stored coefficients of the RVS spectrum and BP-RP (no parallax, no archive parameters).
rs = M_G(parallax) - M_G(spectrum, colour); positive = too faint."""
import numpy as np, pandas as pd
C=[f"c{i}" for i in range(52)]
def scale(Z): m=np.median(Z,0); return m,1e-9+1.48*np.median(abs(Z-m),0)
def des(Z,b,sc):
    Z=np.clip((Z-sc[0])/sc[1],-6,6); b=(b-1.2)/.25; k=Z[:,:14]
    return np.array([np.ones(len(b)),b,b*b,b**3,b**4]+list(Z.T)+[k[:,i]*b for i in range(14)]+[k[:,i]*k[:,j] for i in range(10) for j in range(i,10)]+[k[:,i]**3 for i in range(8)]).T
def solve(x,y): A=x.T@x; A[np.diag_indices(len(A))]+=2.; return np.linalg.solve(A,x.T@y)
def train(s,it=8,nf=5):
    """s: coefficients, bp_rp, mg, r0 (start). Returns out-of-fold residual and the final model."""
    Z=s[C].values.astype(float); sc=scale(Z); x=des(Z,s.bp_rp.values.astype(float),sc); y=s.mg.values.astype(float); fold=(s.source_id.values//7919)%nf; r=s.r0.values.astype(float)
    for _ in range(it):
        m=np.median(r[abs(r)<.2]); sg=1.48*np.median(abs(r[r>-.15]-m)); ok=(r>m-1.5*sg)&(r<m+3*sg); p=np.zeros(len(s))
        for f in range(nf): p[fold==f]=x[fold==f]@solve(x[ok&(fold!=f)],y[ok&(fold!=f)])
        r=y-p
    return r,(sc,solve(x[ok],y[ok]))
def predict(s,mod): return des(s[C].values.astype(float),s.bp_rp.values.astype(float),mod[0])@mod[1]
