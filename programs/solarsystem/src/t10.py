import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, time
J.JD='data/solarsystem/jt/'; B=J.Bin(0); rows=[]; tks=np.arange(-4500,5900,60.); K=[]; res=[]
for i in range(len(B.rec)):
    if B.a[i+1]==B.a[i] or B.ga[i+1]-B.ga[i]<20: continue
    d=B.get(i); t0=time.time(); p=J.fit(d); c,e,r,_=p.solve(); c3,e3,r3,_=p.solve(p.Ang[:,1:2]); c1,e1,_,_=p.solve(p.Ang); t1=time.time(); k=J.scan(p,tks); t2=time.time()
    pg=J.Prob(d,ground=False,trkeep=p.tk); pg.scale_gaia(p.f); cg,eg,_,_=pg.solve(pg.Ang[:,1:2]); nu=len(r)-len(c); s=np.sqrt(p.sig**2+p.b**2); w=p.raw(c)
    rows.append((d['num'],d['H'],p.f,p.nG,p.ngp,p.ngdrop,p.ntdrop,(r**2).sum()/max(1,nu),c3[-1],e3[-1],cg[-1],eg[-1],c1[-3],e1[-3],c1[-1],e1[-1],k[:,1].max(),k[:,4].max(),k[:,3].min(),np.median(k[:,3]),t1-t0,t2-t1)); K.append(k)
    h=d['h'][p.m]; res.append(np.c_[h[:,1],w[p.nG:p.nG+p.ngp],w[p.nG+p.ngp:],p.sig[p.nG:p.nG+p.ngp],p.b[p.nG:p.nG+p.ngp],p.b[p.nG+p.ngp:],h[:,0]])
a=np.array(rows); np.set_printoptions(precision=3,suppress=True,linewidth=200); print(len(a)); print(np.median(a,0)); mad=lambda x:1.4826*np.median(np.abs(x-np.median(x)))
print('A2/s scatter',mad(a[:,8]/a[:,9]),'mean',np.median(a[:,8]/a[:,9]),'Gaia only',mad(a[:,10]/a[:,11]),'A1',mad(a[:,12]/a[:,13]),'A3',mad(a[:,14]/a[:,15])); print('sigma A2 pct',np.percentile(a[:,9],[5,25,50,75,95])); print('max T dchi2 pct',np.percentile(a[:,16],[50,75,90,97,100]),'RTN',np.percentile(a[:,17],[50,75,90,97,100])); print('sigT med by time',np.median([k[::20,3] for k in K],0))
k=np.argsort(-a[:,16])[:12]; print(a[k][:,[0,1,2,3,4,5,6,7,8,9,16,17]])
R=np.concatenate(res)
for st in ['G45','703','T05','T08','F51','F52','G96','D29','I41','W84','691','704','699','644','645','608','V06','M22','W68']:
    g=R[R[:,0]==J.code(st)]; 
    if len(g)>30: print(st,len(g),'med',np.median(g[:,1:3],0),'scat/sig',mad(g[:,1]/np.hypot(g[:,3],g[:,4])),mad(g[:,2]/np.hypot(g[:,3],g[:,5])))
