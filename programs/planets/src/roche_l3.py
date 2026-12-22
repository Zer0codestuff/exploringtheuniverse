import sys; sys.argv=['roche.py','1651602052744098560']; sys.path.insert(0,'programs/planets/src'); from roche import *
sid=1651602052744098560; P=pd.read_csv(f'data/planets/eb/etv/{sid}.csv').P.iloc[0]; x,m,sd,L=folded(sid,P); p0=x[m.argmin()]; rng=np.random.default_rng(3)
names='inc q f1 f2 sb g1 g2 alb dph norm'.split(); lo=np.array([50,.1,.4,.4,.05,.2,.2,0,-.02,.95]); hi=np.array([90,2.,.999,.999,1.5,1.6,1.6,2.5,.02,1.05])
for l3 in (0.,.1,.2,.3,.4):
    best=None
    for k in range(4):
        fn=lambda v:(v[9]*lc(x-p0-v[8],v[0],v[1],v[2],v[3],v[4],l3,v[5],v[6],v[7])-m)/.002; v0=[rng.uniform(65,86),rng.uniform(.2,1),rng.uniform(.6,.9),rng.uniform(.5,.95),rng.uniform(.08,.3),.8,.5,.9,0,1.]
        r=least_squares(fn,v0,bounds=(lo,hi),x_scale=[3,.1,.05,.05,.1,.3,.3,.3,.002,.005],diff_step=3e-3,max_nfev=30)
        if best is None or r.cost<best.cost: best=r
    print('third light %.1f chi2 %.1f'%(l3,2*best.cost),' '.join('%s %.3f'%z for z in zip(names,best.x)),flush=True)
