"""Robustness of the ultradense solution: encounters of the leading targets, and solutions without very close encounters."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from ultra import *
T=data(); ref=refmass(); e=[(int(t[0]),int(a),q[0]*1e6,q[1],2010+q[2]/365.25) for t in T for a,q in zip(t[1],t[5])]; e=pd.DataFrame(e,columns=['tg','body','dv','b','yr']); u=pd.read_csv('programs/solarsystem/ultradense_carry2012.csv').set_index('num')
print(e[e.body==445].sort_values('dv',ascending=False).head(5).round(5).to_string()); print(e[e.body==33].sort_values('dv',ascending=False).head(12).round(5).to_string()); print('encounters below 0.001 au:',(e.b<.001).sum(),'dv above 300:',(e.dv>300).sum()); print(e[(e.b<.0006)].sort_values('b').head(25).round(5).to_string())
F=M.info(T); keep=sorted(a for a,v in F.items() if v[0]<1. or a in SPEC); ix={a:i for i,a in enumerate(keep)}; pr=lambda a:100. if a in SPEC else 3.; ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number')
R={}
for lab,bad in (('all',set()),('b>0.001',set(e.tg[(e.b<.001)])),('b>0.003',set(e.tg[(e.b<.003)&(e.dv>1)])),('dv<150',set(e.tg[e.dv>150]))):
    x,er,C=M.solve(T,keep,pr,drop=bad); print(lab,'dropped',len(bad)); 
    for a in list(u.index)+[1,2,4,10,16,87,216,22]:
        if a in ix: m=F[a][2]*f/G; v=np.pi/6*(ph.D[a]*1e3)**3*1e3; R.setdefault(a,{})[lab]='%.2f+-%.2f'%(m*(1+x[ix[a]])/v,m*er[ix[a]]/v)
print(pd.DataFrame(R).T.to_string())
