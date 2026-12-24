"""Goal K forecast: evolved hosts with an orbit: age and mass from MIST, companion mass if dark, their errors, and the lowest white dwarf mass a single parent star of that age can leave."""
import glob,re,numpy as np,pandas as pd
D='data/dynamics/cut/';o=pd.read_parquet('data/dynamics/third/orbits.parquet');o=o.sort_values('significance',ascending=False).drop_duplicates('source_id');h=pd.read_parquet(D+'hosts.parquet');d=o.merge(h,on='source_id');d=d[(d.parallax>1.25)&(d.significance>15)&(d.a0>0)&d.bp_rp.notna()]
d['plxe']=d.parallax_error/d.parallax;d['ag']=d.ag.fillna(0);d['e']=d.ebpminrp.fillna(0);d['MG']=d.phot_g_mean_mag+5*np.log10(d.parallax)-10-d.ag;d['c']=d.bp_rp-d.e;d['feh']=d.mh.fillna(-.1).clip(-1.5,.4)
G=[]
for f in glob.glob('data/planets/iso/x/*/*.cmd'):
    z=float(re.search(r'feh_([mp][\d.]+)_',f)[1].replace('m','-').replace('p',''))
    if z<-1.6 or z>.5:continue
    hd=[l for l in open(f) if l.startswith('# EEP')][0].split()[1:];t=pd.read_csv(f,sep=r'\s+',comment='#',header=None,names=hd,usecols=lambda c:c in('EEP','log10_isochrone_age_yr','initial_mass','star_mass','Gaia_G_EDR3','Gaia_BP_EDR3','Gaia_RP_EDR3'));t.columns=[c.replace('_EDR3','').replace('_DR2Rev','') for c in t.columns];t['z']=z;G.append(t)
G=pd.concat(G);G=G[G.log10_isochrone_age_yr.between(8.3,10.14)];print('grid',len(G),sorted(G.z.unique()))
wd=G[(G.EEP>1450)].groupby(['z','log10_isochrone_age_yr']).star_mass.min()
if len(wd):print('lowest white dwarf mass by age in MIST, [Fe/H]=0:',{round(10**(k-9),1):round(v,3) for k,v in wd.xs(0.).items() if abs(k*10%2)<.05})
g=G[G.EEP.between(202,605)].copy();g['MG']=g.Gaia_G;g['c']=g.Gaia_BP-g.Gaia_RP;g['age']=10**(g.log10_isochrone_age_yr-9);g['w']=np.gradient(g.initial_mass).clip(0,.05)*g.initial_mass**-2.35*g.age
# evolved region: between turn-off and base of the giant branch, and giants
sub=d.MG.between(2.0,4.1)&d.c.between(.72,1.1)&(d.MG<4.1-1.2*(.95-d.c).clip(0)*2);gi=(d.MG<3.6)&(d.c>1.1);print('orbits',len(d),'in subgiant box',sub.sum(),'giants',gi.sum(),'G<16 dwarfs MG>4.5',(d.MG>4.5).sum())
rng=np.random.default_rng(1);R=[]
for nm,k in(('subgiant',sub),('giant',gi)):
    q=d[k].sample(min(2500,k.sum()),random_state=1)
    for s in q.itertuples():
        sm=np.hypot(.04,2.17*s.plxe+.05*(s.ag>0));sc=.02;sz=.12;x=np.exp(-.5*(((g.MG.values-s.MG)/sm)**2+((g.c.values-s.c)/sc)**2+((g.z.values-s.feh)/sz)**2))*np.nan_to_num(g.w.values)
        if x.sum()<=0:continue
        x/=x.sum();a=np.log(g.age.values);A=(x*a).sum();m=(x*g.star_mass.values).sum();sA=((x*(a-A)**2).sum())**.5;sM=((x*(g.star_mass.values-m)**2).sum())**.5;pev=x[g.EEP.values>=454].sum()
        F=(s.a0/s.parallax)**3/(s.period/365.25)**2;m2=.5
        for _ in range(60):m2=(F*(m+m2)**2)**(1/3)
        dm=lambda M,f:(lambda y:[y:=(F*f*(M+y)**2)**(1/3) for _ in range(60)][-1])(.5);ea=3*np.hypot(1/s.significance,s.plxe);e=np.hypot(dm(m+sM,1)-m2,dm(m,1+ea)-m2);R.append((nm,s.source_id,s.period/365.25,s.eccentricity,np.exp(A),sA,m,sM,pev,m2,e/m2,s.MG,s.c,s.parallax,len(d[k])/len(q)))
r=pd.DataFrame(R,columns='kind source_id P ecc age sage m1 sm1 pev m2 em2 MG c plx scale'.split());r.to_parquet(D+'fc.parquet')
for nm,q in r.groupby('kind'):
    S=q.scale.iloc[0];n=lambda k:int(k.sum()*S);A=q.sage<.2;B=q.em2<.07;E=q.pev>.9;W=q.m2.between(.3,.9);print(nm,'all',n(E|~E),'| evolved',n(E),'| age error < 20%',n(E&A),'| companion if dark 0.3 to 0.9 with error < 7%',n(E&A&B&W),'| of these 0.3-0.5:',n(E&A&B&q.m2.between(.3,.5)),' 0.5-0.75:',n(E&A&B&q.m2.between(.5,.75)),'| ecc < 0.1',n(E&A&B&W&(q.ecc<.1)),'| ecc<.1 and .3-.5',n(E&A&B&q.m2.between(.3,.5)&(q.ecc<.1)));k=E&A&B&W;print('   median host mass',q.m1[k].median().round(2),'5-95%',q.m1[k].quantile([.05,.95]).round(2).tolist(),'host mass error',(q.sm1/q.m1)[k].median().round(3),'companion error',(q.em2*q.m2)[k].median().round(3))
# alternative: K dwarf hosts, where a red dwarf of the same pull is bright enough to be seen
import sys;sys.path[:0]=['programs/dynamics'];import mlr;import lightfam as F2
k=d[d.MG.between(6.2,8.2)&(d.plxe<.02)&(d.significance>40)].copy();k['m1']=mlr.mass(k.MG.values);f=(k.a0/k.parallax)**3/(k.period/365.25)**2;m2=np.full(len(k),.5)
for _ in range(60):m2=np.cbrt(f*(k.m1+m2)**2)
k['m2']=m2;k['P']=k.period/365.25;print('\nK dwarf hosts (MG 6.2 to 8.2)',len(k),'with companion if dark [0.2-0.35, 0.35-0.48, 0.48-0.75, 0.75-0.9]:',np.histogram(k.m2,[.2,.35,.48,.75,.9])[0].tolist(),'and ecc < 0.1:',np.histogram(k.m2[k.eccentricity<.1],[.2,.35,.48,.75,.9])[0].tolist())
c=k[(k.eccentricity<.1)];print('ecc < 0.1, by period [yr] (rows) and mass:');print(pd.crosstab(pd.cut(c.P,[.05,.3,1,2,3,5,9]),pd.cut(c.m2,[.2,.35,.48,.52,.75,.9])));c=k[k.eccentricity>.25];print('ecc > 0.25:');print(pd.crosstab(pd.cut(c.P,[.05,.3,1,2,3,5,9]),pd.cut(c.m2,[.2,.35,.48,.52,.75,.9])))
for M in(6.5,7.2,8.):
    m=float(mlr.mass(np.array([M]))[0]);a0=F2.absmag(np.array([m]))[0];print('host MG',M,'mass',round(m,2),'red dwarf adds in K beyond G:',{x:round(float((-2.5*np.log10(1+10**(-.4*(F2.absmag(np.array([x]))[0]-a0))))[0]-(-2.5*np.log10(1+10**(-.4*(F2.absmag(np.array([x]))[0]-a0))))[5]),3) for x in(.25,.35,.45,.55)})
