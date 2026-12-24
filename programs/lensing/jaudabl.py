import sys; sys.path.insert(0,'programs/lensing'); from jaudfit import *
d=load()
for k,n in ((2,'SATURN'),(1,'JUPITER')):
    x=d[d.planet==k]; print(n); B=cutB(x); A=cutA(x)
    cb2=lambda h: np.c_[h.main,h.inst,60/h.b,(60/h.b)**2]; cbp=lambda h: np.c_[cb2(h),-10**(.4*(np.clip(h.g,10,17)-15))*h.al/h.b/(h.b/60)**2]; nh=lambda h:np.c_[h.main,h.inst]; ni=lambda h:np.c_[h.main,60/h.b*0+1e-9*h.b,60/h.b]
    show('B',fit(B,colsB(B),kn=15.,slope=2)); show('B slope const',fit(B,colsB(B),kn=15.)); show('B nodes 20',fit(B,colsB(B),kn=20.,slope=2)); show('B nodes 30',fit(B,colsB(B),kn=30.,slope=2)); show('B nodes 8',fit(B,colsB(B),kn=8.,slope=2)); show('B + 1/b2',fit(B,cb2(B),kn=15.,slope=2)); show('B + 1/b2 + pull',fit(B,cbp(B),kn=15.,slope=2)); show('B no halo',fit(B,nh(B),kn=15.,slope=2))
    for lo in (45,60,90,120): 
        for hi in (1200,2400,3600): z=x[(x.b>lo)&(x.b<hi)&(x.ac.abs()>35)&(x.chi0<4)].reset_index(drop=True); show(f'B b {lo}-{hi}',fit(z,colsB(z),kn=15.,slope=2))
    show('A',fit(A,colsA(A))); show('A slope time',fit(A,colsA(A),slope=2)); show('A nodes 15',fit(A,colsA(A),kn=15.)); z=A[A.b<2400].reset_index(drop=True); show('A b<2400',fit(z,colsA(z)))
