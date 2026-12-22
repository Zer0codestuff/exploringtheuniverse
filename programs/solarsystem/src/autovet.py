"""Automatic vetting of every object above a loose cut: worst case of |z| when any Gaia visit, any station, or any half of the ground data is left out, and when
encounter masses are ten times freer. autovet.py [zcut Scut] -> programs/solarsystem/autovet.csv"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, pandas as pd, os
from final import load
def variants(d,p):
    t=d['geo'][:,0]; v=np.r_[0,np.cumsum(np.diff(t)>1.5)]; st=d['h'][:,1].astype(int); h=d['h'][:,0]
    for u in range(v.max()+1):
        if (v==u).any() and (p.tk&(v==u)).any(): yield 'visit %.2f'%(2010+t[v==u][0]/365.25),dict(gkeep=p.gk,trkeep=p.tk&(v!=u))
    for u in np.unique(st): yield 'station '+J.uncode(u),dict(gkeep=p.gk&(st!=u),trkeep=p.tk)
    for a in range(1995,2027,3): yield f'years {a}-{a+3}',dict(gkeep=p.gk&~((h/365.25+2010>=a)&(h/365.25+2010<a+3)),trkeep=p.tk)
    yield 'free masses',dict(gkeep=p.gk,trkeep=p.tk,massfac=10.)
def main(zc=4.5,sc=30.):
    c,g,K=load(); L=pd.read_csv('programs/solarsystem/ranking.csv').drop_duplicates('num').set_index('num').stat; q=c[c.good&c.num.isin(L.index)].drop_duplicates('num'); o=[]; cur=None   # objects and statistic of rank.py; cur=None
    for r in q.sort_values(['rep','bin']).itertuples():
        if cur!=(r.rep,r.bin): J.JD='data/solarsystem/rep/' if r.rep else 'data/solarsystem/joint/'; B=J.Bin(r.bin); cur=(r.rep,r.bin)
        d=B.get(int(np.flatnonzero(B.rec[:,1]==r.num)[0])); p=J.fit(d); z=np.array([r.zA1,r.zA2,r.zA3]); test={'impulse':'K','impulse3':'K3'}.get(L[r.num],L[r.num]); s0=None; w=[]
        def stat(q):
            q.scale_gaia(p.f)
            if test=='K3': k=J.scan(q,[r.k3_t])[0]; return np.sqrt(max(0,k[4]))
            if test=='K': k=J.scan(q,[r.k_t])[0]; return k[2]/k[3] if k[3]>0 else 0
            j=int(test[1])-1; a,e,_,_=q.solve(q.Ang[:,j:j+1]); return a[-1]/e[-1]/K[test]
        s0=stat(J.Prob(d,gkeep=p.gk,trkeep=p.tk))
        for lab,kw in variants(d,p):
            try: w.append((stat(J.Prob(d,**kw))*np.sign(s0),lab))
            except Exception: pass
        w.sort(); o.append(dict(num=r.num,bin=r.bin,rep=int(r.rep),mb=r.mb,H=r.H,a=r.a,e=r.e,f=r.f,nG=r.nG,test=test,z=s0,k_t=2010+r.k_t/365.25,k_T=r.k_T,k_eT=r.k_eT,worst=w[0][0],worst_by=w[0][1],second=w[1][0],second_by=w[1][1],bmin=min([m[3] for m in d['mc']],default=np.nan)))
    d=pd.DataFrame(o); d.to_csv('programs/solarsystem/autovet.csv',index=False,float_format='%.4g'); pd.set_option('display.width',250); print(d.sort_values('worst',ascending=False).round(3).to_string())
if __name__=='__main__': main(*map(float,sys.argv[1:]))
