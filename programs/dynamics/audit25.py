"""Audit of faint-nitrogen-stars-low-mass: wide companions, 43 nitrogen-rich stars against 10 ordinary dwarfs each, matched in distance, colour and G over the whole distance range (sample: every 12th bulk file)"""
src=open('programs/dynamics/audit20.py').read().split("R=go(")[0];exec(src)
import os
p=pd.concat([x for x in (pd.read_parquet(f) for f in glob.glob('data/dynamics/third/fgk/*.parquet')) if len(x)],ignore_index=True);p=p.astype({c:float for c in p.columns if c!='source_id'});p['MG']=p.phot_g_mean_mag+5*np.log10(p.parallax/100);ms=np.interp(p.bp_rp,[.3,.6,.8,1.,1.5,2.],[2.2,3.9,5.1,6.1,7.6,8.8]);p=p[(abs(p.MG-ms)<.6)&(p.ruwe<1.25)].reset_index(drop=True)
def star(i):
    for a in range(3):
        s=viz(Source=str(i))
        if len(s):return s.iloc[0]
with ThreadPoolExecutor(5) as E:N0=list(E.map(star,[i for i,_ in ids]))
cid=[];own=[]
for (i,g),s in zip(ids,N0):
    if s is None:continue
    c=float(s['BP-RP']);d=(np.log(p.parallax/s.Plx)/.12)**2+((p.bp_rp-c)/.08)**2+((p.phot_g_mean_mag-s.Gmag)/.8)**2;k=d.nsmallest(10).index;cid+=p.source_id[k].tolist();own+=[g]*10
Q=go(cid);A=go([i for i,_ in ids]);lim=lambda r,lo,hi:isinstance(r[2],list) and any(lo<c[1]<hi for c in r[2])
for lo,hi in((0,3e4),(300,1e4)):
    for g in('17','27'):
        q=[r for r,o in zip(Q,own) if o==g and r[2] is not None];a=[r for r,(_,o) in zip(A,ids) if o==g and r[2] is not None];n=sum(lim(r,lo,hi) for r in q);m=sum(lim(r,lo,hi) for r in a);f=n/len(q);print(f'{lo:.0f} to {hi:.0f} AU, group {g}: nitrogen-rich {m} of {len(a)}, control {n} of {len(q)} ({100*f:.1f}%), expected {f*len(a):.1f}, P(0) {(1-f)**len(a):.3f}')
