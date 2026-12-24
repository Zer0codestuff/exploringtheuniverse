import sys; sys.path.insert(0,'programs/lensing'); from jaudfit import *
d=load(); mg=lambda h:10**(.4*(np.clip(h.g,10,17)-15))
def P(h,p,m=True): return -(mg(h) if m else 1)*h.al/h.b/(h.b/60)**p
for k,n in ((2,'SATURN'),(1,'JUPITER')):
    x=d[d.planet==k]; A=cutA(x); print(n)
    base=lambda h: np.c_[h.main,h.inst,60/h.b,(60/h.b)**2]
    for nm,f in (('no pull',base),('pull b^-1 faint',lambda h:np.c_[base(h),P(h,1)]),('pull b^-2 faint (theirs)',lambda h:np.c_[base(h),P(h,2)]),('pull b^-3 faint',lambda h:np.c_[base(h),P(h,3)]),('pull b^-2 same for all',lambda h:np.c_[base(h),P(h,2,False)]),('main x (G-14)',lambda h:np.c_[base(h),h.main*(h.g-14)]),('main x log b',lambda h:np.c_[base(h),h.main*np.log(h.b/120)]),('main x colour',lambda h:np.c_[base(h),h.main*(np.nan_to_num(h.nueff,nan=1.5)-1.5)])):
        r=fit(A,f(A)); show(nm,r); print('       last column %.4f +- %.4f'%(r[0][-1],r[1][-1]))
    for lo,hi in ((0,11),(11,12),(12,13),(13,14),(14,15),(15,17)):
        z=A[(A.g>=lo)&(A.g<hi)].reset_index(drop=True)
        try: show(f'no pull G {lo}-{hi}',fit(z,base(z)))
        except Exception as e: print(lo,hi,e)
