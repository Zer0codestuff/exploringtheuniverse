"""Audit of laser-lines-250-million-stars: limit, excluded wavelengths, power, width of the unexplained line, its neighbours"""
import sys,numpy as np,pandas as pd
N='nodes/laser-lines-250-million-stars/';sys.path.insert(0,N+'lib');import spec as L,natural as A,power as P,remote as RR
M=pd.read_csv(N+'limits.csv');n=M.below_1MW[:3].sum();print('1. stars within 100 pc',M.stars[:3].sum(),'below 1 MW',n,'limit with 3.0/0.9: 1 in',round(n*.9/2.996))
D=pd.read_csv(N+'lines.csv.gz');F=pd.read_csv(N+'files.csv.gz');print('spectra',F.spectra.sum(),'lines',D.groupby('sgn').size().to_dict())
w=846+.025*np.arange(961);ex=lambda l:(abs(w[:,None]-np.asarray(l,float)[None])<.0755).any(1);fz=ex(A.FROZEN);al=ex(A.W)
b=D[D.sgn>0];print('2. excluded: frozen list',round(fz.mean(),3),'all listed lines',round(al.mean(),3));print(b.cls.value_counts().to_dict())
g=b[b.cls=='many other stars have a line at the same wavelength'] if (b.cls=='many other stars have a line at the same wavelength').any() else b[b.cls.str.contains('many|wavelength')];mk=np.zeros(961,bool);mk[np.unique(g.bin)]=1;print('bins used by "many other stars"',mk.sum(),'share beyond the lists',round((mk&~al).mean(),3));e=b[b.cls.str.contains('edge')];print('edge bins',e.bin.min(),e.bin.max(),sorted(set(e.bin))[:5],((e.bin<100).sum(),(e.bin>860).sum()))
print('all masks together',round((al|mk).mean(),3))
# 3 power from first principles: photon energy, Airy gain 4 pi A / lambda^2
lam=858e-9;pc=3.0857e16;A10=np.pi*25;f=lambda W,d:W*4*np.pi*A10/lam**2/(4*np.pi*(d*pc)**2)
for d in(25,75,350):print(f'   1 MW, 10 m, {d} pc: {f(1e6,d):.3g} W/m2; node: {1e6/P.power(1.,d):.3g}')
# 4 flux scale checked with the star itself
B=pd.read_csv(N+'survivors.csv');s=B[B.source_id==5266564936456656128].iloc[0];fl,p=RR.footer(RR.CDN+s.key,int(s['size']));cols=['source_id','flux','flux_error','index','combined_ccd_in_index','combined_ccds']
for a,c in RR.spans(p.metadata,cols,[int(s.rg)]):fl.add(a,RR.rng(RR.CDN+s.key,a,c))
T=p.read_row_group(int(s.rg),columns=cols);ids=T['source_id'].to_numpy();fx=L._dense(T['flux'],np.float32);er=L._dense(T['flux_error'],np.float32);nc=L.nccd(T);cc=T['combined_ccds'].to_numpy();Q=np.load(N+'lib/basis.npz')['Q'];i=int(np.flatnonzero(ids==s.source_id)[0])
near=np.argsort(abs(np.arange(len(ids))-i))[:1500];near=np.sort(near);r,wt,ok,mo,co,sn,err=L.residual(fx[near],er[near],nc[near],cc[near],Q);k=int(np.flatnonzero(near==i)[0]);c=np.nanmedian(fx[i]);print('4. star flux median',c,'S/N',round(float(sn[k]),1),'residual around the line',np.round(r[k,843:860]/c,3).tolist());print('   errors',np.round(er[i,843:860]/c,3).tolist())
y=r[k]/c;iv=wt[k]*c*c;x=np.arange(961)
def fit(own):
    best=(1e9,);fw=np.hypot(3.,own/ (299792.458*.025/867.66))
    for x0 in np.arange(849,853,.1):
        t=np.exp(-.5*((x-x0)/(fw/2.3548))**2);q=abs(x-x0)<25;a=(t*y*iv)[q].sum()/(t*t*iv)[q].sum();chi=((y-a*t)**2*iv)[abs(x-851)<25].sum();best=min(best,(chi,x0,a))
    return best
v=np.array([0,5,10,15,20,25,30,40,60,80,100]);res=[fit(z) for z in v];c0=min(z[0] for z in res);print('5. own width [km/s], delta chi2, peak:',[(int(a),round(z[0]-c0,2),round(z[2],3)) for a,z in zip(v,res)]);print('   chi2 per point of best fit',round(c0/50,2),'centre',res[0][1])
EW=res[0][2]*3*1.0645*.025;Fl=9.6e-10*10**(-.4*s.grvs)*EW*10*1e-3;print(f'   line flux from GRVS {Fl:.3g} W/m2; node formula for S = {s.S1}: {P.flux_limit(s.grvs,s.nccd,s.S1):.3g}')
print(f'   as a 10 m laser at 2000 pc: {P.power(Fl,2000)/1e6:.0f} MW')
# 6 how often such a line appears by chance or as artefact: bright and dark lines like it
z=D[(D.S1.abs()>7)&(D.sn>30)];print('6. spectra with S/N > 30: lines left at the end bright',((z.cls=='left')&(z.sgn>0)).sum(),'dark',((z.cls=='left')&(z.sgn<0)).sum());dk=D[(D.cls=='left')&(D.sgn<0)];print('   dark lines left: S/N quantiles',dk.sn.quantile([.1,.5,.9]).round(0).tolist(),'share narrow like it',round((dk.S1.abs()>dk.S3.abs()*1.2).mean(),2))
print('   all lines, any class, within 2 bins of bin 851 rest or 867',D[(D.bin-851).abs()<=2].groupby(['sgn','cls']).size().to_dict())
