"""Light curve of the near-Earth body from single TESS frames: flux at the predicted place over the flux expected from distance and phase; period search with bootstrap. unk_neolc.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_tess2 as T2,unk_neopred as P,unk_link as L; D=T2.D; s=P.load(sys.argv[1]); y,t0=s['y'],s['t0']; R=[]
for a,b in ((-3.2,-.2),(-.2,1.8),(3.8,5.2),(8.8,12.4)):
    S=T2.stamps(y,t0,a,b,h=10)
    for q in S: p=T2.psf(q,0.,0.)[0]; d=(p*p/q['v']).sum(); R.append((q['t'],(p*q['im']/q['v']).sum()/d,1/np.sqrt(d)))
t,f,e=np.array(R).T; o=np.argsort(t); t,f,e=t[o],f[o],e[o]; tp=T2.tess(); X=L.Q.prop(t0,y[None],np.zeros((1,3)),t)[:,0,:3]; O=tp(t); S0=np.array([L.Q.planets(x)[0] for x in t]); v=X-O; r=np.linalg.norm(v,axis=1); H=X-S0; h=np.linalg.norm(H,axis=1); al=np.arccos((v*H).sum(1)/r/h); V=22.86+5*np.log10(r*h)+P.ph(al); g=10**(-.4*(V-20.44)); x,ex=f/g,e/g; k=ex<5*np.median(ex); t,x,ex=t[k],x[k],ex[k]; w=1/ex**2; m=(w*x).sum()/w.sum(); c0=(w*(x-m)**2).sum(); print(len(t),'frames; mean ratio %.2f +- %.2f (T - V = %.2f), S/N %.1f, chi2 about the mean %.0f'%(m,w.sum()**-.5,-2.5*np.log10(m),m*np.sqrt(w.sum()),c0)); sc=c0/(len(t)-1); np.savez(D+'lc.npz',t=t,x=x,ex=ex)
fr=np.arange(.05,24,.01)
def pw(x):
    o=np.zeros(len(fr)); A=np.zeros(len(fr)); x0=x-(w*x).sum()/w.sum()
    for i,q in enumerate(fr): M=np.c_[np.ones(len(t)),np.cos(2*np.pi*q*t),np.sin(2*np.pi*q*t)]; W=M*w[:,None]; c=np.linalg.solve(M.T@W,W.T@x0); o[i]=c@(W.T@x0); A[i]=np.hypot(c[1],c[2])
    return o/sc,A
p,A=pw(x); i=np.argsort(-p)[:400]; u=[]
for j in i:
    if all(abs(fr[j]-fr[l])>.08 for l in u): u.append(j)
    if len(u)>5: break
print([(round(24/fr[j],2),'h dchi2 %.1f'%p[j],'amplitude over mean %.2f'%(A[j]/m)) for j in u]); rng=np.random.default_rng(0); N=[pw(rng.permutation(x*0+m+(x-m)/ex*1.)*1.*ex if 0 else m+rng.permutation((x-m)/ex)*ex)[0].max() for _ in range(60)]; print('permutations: best dchi2 median %.1f max %.1f'%(np.median(N),max(N)))
b=np.arange(-3.25,12.5,.25); print('6 h bins (day, ratio to mean, error):',[(round(float(a+.125),2),round(float((w[q]*x[q]).sum()/w[q].sum()/m),2),round(float(w[q].sum()**-.5/m),2)) for a in b for q in [(t-t0>=a)&(t-t0<a+.25)] if q.sum()>4])
