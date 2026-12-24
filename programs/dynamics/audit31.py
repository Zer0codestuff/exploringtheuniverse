"""Audit of dark-matter-not-billion-sun-black-holes: limit with other efficiencies, counts and samples (uses the node's lens draw, own checks of the weights)"""
import sys,numpy as np,pandas as pd;N='nodes/dark-matter-not-billion-sun-black-holes/';sys.path.insert(0,N);sys.dont_write_bytecode=True;import limit as L
from scipy.stats import beta
S=pd.read_csv(N+'data/spectroscopic_quasars.csv.gz');W=pd.read_csv(N+'data/photometric_quasars_slice.csv');J=pd.read_csv(N+'data/injected_pairs.csv');E=L.Efficiency(J);rg=np.random.default_rng(1);n=800000
print('S G quantiles',S.G.quantile([.1,.5,.9]).round(2).tolist(),'z',S.z.quantile([.1,.5,.9]).round(2).tolist(),'| W',W.G.quantile([.1,.5,.9]).round(2).tolist(),W.z.quantile([.1,.5,.9]).round(2).tolist(),len(W))
qs,qw=L.draw(S.z.values,S.G.values,len(S),n,rg),L.draw(W.z.values,W.G.values,305338,n,rg);m0=9.125
def parts(q,m,cnt):
    D=q['unit']*10**(m/2);win=(D>60)&(D<200)&(q['share']>.2);w=q['w']*cnt(q['G']+2.5*np.log10(q['mt']))/cnt(q['G']);e=E(D,q['share'],q['G']);return (w*e).sum(),(w*win).sum(),np.average(q['G'][win],weights=w[win]),np.average(2.5*np.log10(q['mt'][win]),weights=w[win]),np.average(q['mt'][win],weights=q['w'][win])
flat=lambda g:np.ones_like(g);alt={'node':L.counts,'none':flat}
for a,b,g in((-1.3,-3.2,19.6),(-1.3,-3.2,18.8),(-1.5,-3.2,19.1),(-1.1,-2.8,19.1),(-1.16,-3.4,19.1)):alt[f'faint {a} bright {b} break {g}']=lambda m,a=a,b=b,g=g:1/(10**(.4*(a+1)*(m-g))+10**(.4*(b+1)*(m-g)))
XB0=L.XB.copy()
for k,c in alt.items():
    A,B=parts(qs,m0,c),parts(qw,m0,c);r=[]
    for hit,miss in((6,2),(5,3),(7,3)):
        L.XB=beta(hit,miss).ppf((np.arange(40)+.5)/40);r.append(L.limit(9,A[0],B[0]))
    print(f'{k:36s} S: efficiency {A[0]/A[1]:.2f} expected {A[0]:.0f} mean G {A[2]:.2f} | W: {B[0]/B[1]:.2f} {B[0]:.0f} mean G {B[2]:.2f} mean brightening {B[3]:.2f} | limit 5of6 {r[0]:.2e} 4of6 {r[1]:.2e} 6of8 {r[2]:.2e} | S only {L.limit(6,A[0]):.2e}')
L.XB=beta(5,3).ppf((np.arange(40)+.5)/40);A,B=parts(qs,m0,L.counts),parts(qw,m0,L.counts);print('N 11 with 4of6 (Magellanic pairs counted)',L.limit(11,A[0],B[0]))
# range of masses with a limit below 0.1%
for hit,miss in((6,2),(5,3)):
    L.XB=beta(hit,miss).ppf((np.arange(40)+.5)/40);g=np.arange(8.4,9.95,.05);v=[L.limit(9,parts(qs,m,L.counts)[0],parts(qw,m,L.counts)[0]) for m in g];k=g[np.array(v)<1e-3];print(hit,miss,'below 0.1%% from %.2e to %.2e, best %.2e'%(10**k.min(),10**k.max(),min(v)))
# empirical slope of the counts in the two samples by redshift
Q=pd.concat([S.assign(w=1.),W.assign(w=305338/len(W))])
for a,b in((.8,1.5),(1.5,2.2),(2.2,3),(3,5)):
    q=Q[Q.z.between(a,b)];h=np.histogram(q.G,[17,17.5,18,18.5,19,19.5,20],weights=q.w)[0];print(f'z {a}-{b}: slope d log10 N/dG',(2*np.diff(np.log10(h))).round(2),'model',[round(float(np.log10(L.counts(x+.25)/L.counts(x-.25))*2),2) for x in(17.5,18,18.5,19,19.5)])
# deep counts of Palanque-Delabrouille et al. 2016, table 5 (g, all redshifts), and the chance that a real pair is in the photometric sample as measured by audit32.py
g=np.array([15.75,18.75,19.25,19.75,20.25,20.75,21.25]);c=np.log10([38,26413,63722,116766,177430,247074,331487]);pd16=lambda m:10**np.interp(m-.1,g,c)
print('PD16: G taken as g - 0.1 (flatter case)')
for nm,k in(('node counts',L.counts),('PD16',pd16)):
    A,B=parts(qs,m0,k),parts(qw,m0,k)
    for h in((6,2),(6,4),(4,4)):
        L.XB=beta(*h).ppf((np.arange(40)+.5)/40);print(nm,'real pairs in the list',h[0]-1,'of',sum(h)-2,'limit %.2e'%L.limit(9,A[0],B[0]),'11 pairs %.2e'%L.limit(11,A[0],B[0]),'5 pairs %.2e'%(L.limit(5,A[0],B[0])/.96),'S only %.2e, S 8 pairs %.2e'%(L.limit(6,A[0]),L.limit(8,A[0])),'no brightening %.2e'%L.limit(9,parts(qs,m0,flat)[0],parts(qw,m0,flat)[0]),'expected at 1%%: %.0f'%(.01*(A[0]+B[0]*np.median(L.XB))))
L.XB=beta(6,4).ppf((np.arange(40)+.5)/40)
for m in(8,8.6534,9.125,9.6232,10,10.748):print('%.2e'%10**m,'%.2e'%L.limit(9,parts(qs,m,L.counts)[0],parts(qw,m,L.counts)[0]))
v=np.arange(8.4,9.95,.025);y=np.array([L.limit(9,parts(qs,m,L.counts)[0],parts(qw,m,L.counts)[0]) for m in v]);print('below 0.1%%: %.2e to %.2e'%(10**v[y<1e-3].min(),10**v[y<1e-3].max()))
