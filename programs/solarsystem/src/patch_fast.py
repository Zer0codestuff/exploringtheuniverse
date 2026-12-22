# makes a vectorised copy of the perturbation loop for core2 (used by joint.py only)
s=open('programs/solarsystem/src/core2.py').read()
a=s.index('@nb.njit(cache=True)\ndef acc_pert'); b=s.index('@nb.njit(cache=True)\ndef gradB')
new='''@nb.njit(cache=True,fastmath=True)
def acc_pert(x,pl,gmp,ast,gma,skip,out):
    x0=x[0];x1=x[1];x2=x[2]; ax=0.;ay=0.;az=0.
    for p in range(gmp.shape[0]):
        a=pl[p,0]-x0;b=pl[p,1]-x1;c=pl[p,2]-x2; r2=a*a+b*b+c*c; k=gmp[p]/(r2*np.sqrt(r2)); ax+=k*a;ay+=k*b;az+=k*c
    for p in range(gma.shape[0]):
        a=ast[p,0]-x0;b=ast[p,1]-x1;c=ast[p,2]-x2; r2=a*a+b*b+c*c+1e-30; k=gma[p]/(r2*np.sqrt(r2)); ax+=k*a;ay+=k*b;az+=k*c
    if skip>=0:
        a=ast[skip,0]-x0;b=ast[skip,1]-x1;c=ast[skip,2]-x2; r2=a*a+b*b+c*c+1e-30; k=gma[skip]/(r2*np.sqrt(r2)); ax-=k*a;ay-=k*b;az-=k*c
    out[0]=ax;out[1]=ay;out[2]=az
'''
open('programs/solarsystem/src/core3.py','w').write(s[:a]+new+s[b:])
