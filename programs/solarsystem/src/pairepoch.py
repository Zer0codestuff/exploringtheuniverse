"""Free epoch from ATLAS minus another survey, same asteroid within 2 days, station constants put back: the orbit cancels."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A,total as TT; from pairs import pair; from joint import code
if __name__=='__main__':
    d=A.load(); d['Z']=TT.total(d); M=A.field(); S=lambda *a:np.isin(d['st'],[code(s) for s in a]); V=d['cat']==86; at=S('T05','T08','M22','W68')&V
    for nm,a,b in (('ATLAS - Pan-STARRS',at,S('F51','F52')),('ATLAS - F51',at,S('F51')),('ATLAS - F52',at,S('F52')),('ATLAS - G96 (DR2)',at,S('G96')&V),('T05 - F52',S('T05')&V,S('F52')),('T08 - F52',S('T08')&V,S('F52')),('south - F52',S('M22','W68')&V,S('F52')),('G96 - F52 (null)',S('G96')&V,S('F52'))):
        i,k=pair(d,a,b,2.); q=np.arange(len(i)); e=dict(st=d['st'][i],ra=d['ra'][i],de=d['de'][i],t=d['t'][i],num=d['num'][i],Z=d['Z'][i]-d['Z'][k],s=np.hypot(d['s'][i],d['s'][k]))
        for con in (False,True): print('%-20s n %6d %-10s '%(nm,len(i),'constants' if con else 'none')+'  '.join('%s: factor %.3f(%.3f) zero %.2f(%.2f) k(2015.5) %.3f(%.3f)'%((cn,)+TT.fit(e,q,M,cp,con)) for cn,cp in (('both',(0,1)),('RA',(0,)),('Dec',(1,)))),flush=True)
