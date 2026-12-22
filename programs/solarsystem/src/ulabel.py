"""Positions with catalogue labels that the public debiasing table (Eggl et al. 2020) covers: factor on the star motion as reported and after the table."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,atlas as A,total as TT,starw as W; from joint import Ground,ringpix,code
if __name__=='__main__':
    f=np.load('data/solarsystem/pm/starfield.npy'); d=A.load(); d['Z']=TT.total(d); G=Ground(); S=lambda *a:np.isin(d['st'],[code(s) for s in a])
    for nm,ss,c,T0 in (('ZTF Gaia1',('I41',),'U',2015.),('ATLAS Gaia1',('T05','T08'),'U',2015.),('Catalina Gaia1',('G96','703'),'U',2015.),('Pan-STARRS Gaia1',('F51','F52'),'U',2015.),('Catalina UCAC4',('G96','703'),'q',2000.),('D29 UCAC4',('D29',),'q',2000.),('PTF SDSS',('I41',),'N',2005.),('Pan-STARRS 2MASS',('F51',),'L',2000.),('Catalina UCAC2',('G96','703'),'r',2000.)):
        q=S(*ss)&(d['cat']==ord(c)); i=np.flatnonzero(q); px=np.array([ringpix(a,b) for a,b in zip(d['ra'][i],np.radians(d['de'][i]))]); b=G.bias[ord(c)][px]; dy=d['t'][i]-2000; C=np.c_[b[:,0]+dy*b[:,2]/1e3,b[:,1]+dy*b[:,3]/1e3]*1e3; e={k:d[k][i] for k in ('num','t','st','ra','de','s','cat')}; al=np.ones(len(i),bool); o=[]
        for lab,Z in (('as reported',d['Z'][i]+C),('after the table',d['Z'][i])): e['Z']=Z; o.append(lab+' '+' '.join('%s %.2f(%.2f)'%(n,)+() if False else '%s %.2f(%.2f)'%((n,)+tuple(float(v[0]) for v in W.reg(e,al,[f],T0,comp=k)[:2])) for n,k in (('both',(0,1)),('RA',(0,)),('Dec',(1,)))))
        print('%-18s mean date %.1f  %s | table: median motion correction %.1f, %.1f mas/yr'%(nm,e['t'].mean(),' | '.join(o),*np.median(np.abs(b[:,2:]),0)),flush=True)
