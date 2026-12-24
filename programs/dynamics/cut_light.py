"""Goal K forecast: can the light test tell a white dwarf from a red dwarf of the same pull next to an evolved star? Scatter from quiet evolved stars, light of the red dwarf from the dwarf sequence."""
import sys,numpy as np,pandas as pd;sys.path[:0]=['programs/dynamics','.'];import lightfam as F
q=pd.read_csv('nodes/light-test-dark-companions-dr4/quiet_light.csv.gz');Z=F.Zero(q);m,e=F.clean(q);MG=q.phot_g_mean_mag+5*np.log10(q.parallax)-10-.83*q.azero_gspphot.fillna(0);c0=q.phot_bp_mean_mag-q.phot_rp_mean_mag-.42*q.azero_gspphot.fillna(0)
r=Z.res(m,q.parallax.values,q);b=np.isfinite(r).all(1)&(e<.03).all(1)
for nm,k in(('dwarfs MG 4.8-5.8',MG.between(4.8,5.8)),('turn-off and subgiants MG 3.0-4.0, colour 0.75-1.0',MG.between(3,4)&c0.between(.75,1.0)),('subgiants MG 2.6-3.6, colour 0.9-1.1',MG.between(2.6,3.6)&c0.between(.9,1.1)),('lower giants MG 2-3.6, colour > 1.1',MG.between(1,3.6)&(c0>1.1))):
    k=k.values&b
    if k.sum()<30:print(nm,k.sum());continue
    x=r[k];w=(abs(x-np.median(x,0))<4*1.4826*np.median(abs(x-np.median(x,0)),0)).all(1);x=x[w];C=np.cov(x.T);I=np.linalg.inv(C);h=np.median(m[k]+5*np.log10(q.parallax.values[k])[:,None]-10,0);out=[]
    for M in(.3,.4,.45,.5,.55,.6,.7,.8):
        a=F.absmag(np.array([M]))[0];t=-2.5*np.log10(10**(-.4*h)+10**(-.4*a));d=(t-h);s=d[0]-d[3:];s=s-(d[1]-d[2])*1.6*0;out.append(f'{M}: K {-d[5]:.3f} mag, {np.sqrt(s@I@s):.1f} sigma')
    print(nm,'n',k.sum(),'scatter',x.std(0).round(3),'|',';  '.join(out))
