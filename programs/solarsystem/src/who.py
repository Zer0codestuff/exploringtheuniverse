"""Scan of every station and star catalogue label: factor on the star motion since the catalogue epoch. Also saves the star field used by the recipe (G 15 to 17, NSIDE 16, nested)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A,total as TT,starw as W; from joint import uncode
EP={'V':2015.5,'U':2015.,'W':2016.,'X':2016.,'q':2000.,'r':2000.,'t':2000.,'u':2000.,'L':2000.,'N':2005.,'c':1980.,'Z':2015.5,'Y':2000.,'d':1980.}
if __name__=='__main__':
    m,n=W.mean(W.fields(),15,17); f=W.spread(m,n); np.save('data/solarsystem/pm/starfield.npy',f); d=A.load(); d['Z']=TT.total(d); o=[]
    for s in np.unique(d['st']):
        for c in np.unique(d['cat'][d['st']==s]):
            q=(d['st']==s)&(d['cat']==c); k=chr(c)
            if q.sum()<400 or k not in EP: continue
            try: a=W.reg(d,q,[f],EP[k]); r=W.reg(d,q,[f],EP[k],comp=(0,)); e=W.reg(d,q,[f],EP[k],comp=(1,))
            except Exception: continue
            if a[1][0]<.15: o.append((uncode(int(s)),k,q.sum(),d['t'][q].mean(),a[0][0],a[1][0],r[0][0],r[1][0],e[0][0],e[1][0]))
    o.sort(key=lambda x:-x[4]); print('station label n date factor(error) RA Dec')
    for x in o: print('%s %s %6d %.1f  %.2f(%.2f)  %.2f(%.2f)  %.2f(%.2f)'%x)
