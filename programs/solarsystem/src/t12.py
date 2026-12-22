import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np
B=J.Bin(0)
for num in (449925,371129,385522,237122,164725,122321,326121,419520,176123,336929,376721,448120,522321,636121,668527,3122,137722):
    i=np.flatnonzero(B.rec[:,1]==num)[0]; d=B.get(i); p=J.fit(d); c,e,r,_=p.solve(p.Ang[:,1:2]); print(num,'nt',len(d['nu']),'np',len(d['h']),'first med|R|',np.median(np.abs(d['h'][:,4:6]),0).round(2),'max',np.abs(d['h'][:,4:6]).max().round(1),'drop',p.ngdrop,p.ntdrop,'f %.2f'%p.f,'A2 %.2f+-%.2f'%(c[-1],e[-1]),'rchi2 %.2f'%((r**2).sum()/max(1,len(r)-len(c))))
