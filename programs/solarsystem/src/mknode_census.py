"""Data files of nodes/no-hidden-comets-in-main-belt from the finished census."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd,ephem as E,json; from final import load
O='nodes/no-hidden-comets-in-main-belt/'
DROP={401878:(2018.619-2010)*365.25}   # filled with the exact day in main()
def main():
    c,g,K=load(); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); D=c.num.map(ph.D).astype(float); pv=np.where(c.a<2.5,.18,np.where(c.a<2.82,.12,.08)); c['D']=D.where(D>0,1329/np.sqrt(pv)*10**(-c.H/5)); c['good']=c.good.astype(int); c['main_belt']=c.mb.astype(int)
    t=c[['num','H','D','a','e','good','main_belt','nG','ngp','f','A1s','eA1s','n_A1','A2s','eA2s','n_A2','A3s','eA3s','n_A3','k_t','k_S','k_T','k_eT','n_S','k3_t','k3_S','n3_S']].rename(columns=dict(nG='gaia_transits',ngp='ground_points',f='gaia_noise',A1s='A1',eA1s='eA1',n_A1='null_A1',A2s='A2',eA2s='eA2',n_A2='null_A2',A3s='A3',eA3s='eA3',n_A3='null_A3',k_t='kick_day',k_S='kick_dchi2',k_T='kick_um_s',k_eT='ekick',n_S='null_kick',k3_t='kick3_day',k3_S='kick3_dchi2',n3_S='null_kick3'))
    t.sort_values('num').to_csv(O+'census.csv.gz',index=False,float_format='%.4g')
    j=json.load(open('data/solarsystem/cat/jplA2.json')); q=pd.DataFrame(j['data'],columns=j['fields']); JP={str(a):float(b)*1e13 for a,b in zip(q.pdes,q.A2) if b}; JS={str(a):float(b)*1e13 for a,b in zip(q.pdes,q.A2_sigma) if b}
    rng=np.random.default_rng(20261222); mb=c[(c.good==1)&(c.mb)]; pick=[(401878,'rejected'),(139359,'known'),(17511,'known'),(152637,'known'),(141531,'known'),(86667,'known'),(86666,'known'),(3200,'known')]+[(int(n),'random') for n in rng.choice(mb.num.values[mb.num.values!=401878],20,replace=False)]
    iom={k-2000000:v for k,v in E.ast_gm().items()}; f=E.AU**3/86400**2/E.K; rows=[]; P={r.num:(r.GM_km3_s2,r.source) for r in pd.read_csv('nodes/ultradense-asteroids-are-rock/perturbers.csv').itertuples()}; P={k:v for k,v in P.items() if k in iom}
    for n,k in pick:
        r=c[c.num==n]
        if not len(r): print('missing',n); continue
        r=r.iloc[0]; z=np.load(('data/solarsystem/rep/' if r.rep else 'data/solarsystem/joint/')+f'b{int(r.bin):02d}.npz'); rec=z['rec']; mc=z['mc']; i=int(np.flatnonzero(rec[:,1]==n)[0]); tt=z['geo'][z['ix']==i,0];
        if n in DROP: DROP[n]=float(tt[np.argmin(abs(tt-DROP[n]))])
        m=mc[mc[:,0]==i]; ot=[int(x[1]) for x in m if int(x[1]) not in iom]
        for x in m:
            if int(x[1]) not in iom: P[int(x[1])]=(x[2]*f,'assumed from size, or Fuentes-Munoz et al. 2025')
        rows.append(dict(target=n,kind=k,others=' '.join(map(str,ot)),A2=r.A2s,eA2=r.eA2s,JPL=JP.get(str(n),np.nan),eJPL=JS.get(str(n),np.nan),drop_day=DROP.get(n,np.nan)))
    pd.DataFrame(rows).to_csv(O+'check_targets.csv',index=False,float_format='%.5g'); pd.DataFrame([(k,*v) for k,v in sorted(P.items())],columns=['num','GM_km3_s2','source']).to_csv(O+'perturbers.csv',index=False,float_format='%.10g'); print(len(t),len(rows),len(P))
def figure():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy.stats import norm
    d=pd.read_csv(O+'census.csv.gz'); d=d[d.good==1]; m=d[d.main_belt==1]; mad=lambda x:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x))); s=mad(m.A2/m.eA2)/mad(m.null_A2); B,OR,I1,I2='#257de0','#f47230','#191919','#666666'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':I1,'axes.labelcolor':I2,'xtick.color':I2,'ytick.color':I2,'axes.edgecolor':'#cccccc'}); fig,(A,Z)=plt.subplots(1,2,figsize=(12.5,4.9),gridspec_kw=dict(wspace=.42)); k=np.arange(0,6.6,.25); x=(k[1:]+k[:-1])/2
    A.step(k,np.r_[np.histogram((m.A2/m.eA2/s).abs(),k)[0],0],where='post',color=B,lw=2,label='%s main-belt asteroids'%format(len(m),',')); A.step(k,np.r_[np.histogram(m.null_A2.abs(),k)[0],0],where='post',color=OR,lw=2,ls=(0,(4,2)),label='same data, signs flipped (no force)'); A.set_yscale('log'); A.set_ylim(.5,6e5); A.set_xlim(0,10.4)
    o=d[d.main_belt==0].assign(z=lambda q:(q.A2/q.eA2/s).abs()).sort_values('z',ascending=False).head(7); nm={139359:'2001 ME1 (comet)',17511:'(17511)',152637:'(152637)',141531:'(141531)',86667:'(86667)',86666:'(86666)',3200:'Phaethon'}
    for i,r in enumerate(o.itertuples()): h=[90,40,17,8,3.6,1.7,.8][i]; A.plot(r.z,h,'o',ms=8,color=I1,mec='white'); A.annotate(nm.get(r.num,'(%d)'%r.num),(r.z,h),xytext=(8,0),textcoords='offset points',va='center',ha='left',fontsize=8.5)
    q=m.assign(z=(m.A2/m.eA2/s).abs()); q=q[q.z>6.5]; A.plot(q.z,[250]*len(q),'x',color=OR,ms=8,mew=2); [A.annotate('(%d), rejected:\none false transit'%v.num,(v.z,250),xytext=(8,0),textcoords='offset points',va='center',fontsize=8.5) for v in q.itertuples()]; A.axvline(6.5,color='#999999',lw=1); A.text(6.4,3e2,'candidate threshold',fontsize=8.5,color=I2,va='bottom',ha='right',rotation=90); A.set_xlabel('Strength of the sideways force |A2| (standard errors)'); A.set_ylabel('Asteroids per bin'); A.set_title('No lasting push survives in the main belt',loc='left',fontsize=11); A.legend(frameon=False,loc='upper right',fontsize=8.5,bbox_to_anchor=(1.02,.99))
    rho=np.where(m.a>2.7,1700.,2300.); Q=(m.eA2*s*1e-13*1.495978707e11/86400**2/(m.a**2*np.sqrt(1-m.e**2))*np.pi/6*(m.D*1e3)**3*rho/500.).values; q=np.logspace(-3,1.5,60)
    k=pd.read_csv(O+'completeness.csv'); SEEN=lambda z: np.interp(z,np.r_[0,3.5,k.z.values[:-1],100],np.r_[0,0,np.maximum.accumulate(k.both.values[:-1]),1.])  # measured share found, both stages
    for lab,w,c in (('whole main belt',m.a>0,B),('outer belt, beyond 2.82 au',m.a>2.82,OR)): y=np.array([3/max(SEEN(v/Q[w.values]).sum(),1e-9) for v in q]); Z.plot(q,y*1e6,color=c,lw=2,label=lab)
    Z.set_xscale('log');Z.set_yscale('log');Z.set_ylim(8,3e4);Z.set_xlabel('Gas lost to one side (kg/s, 30-year average)');Z.set_ylabel('Asteroids per million, upper limit (95%)');Z.set_title('How common hidden comets can be',loc='left',fontsize=11);Z.legend(frameon=False,fontsize=9); Z.grid(color='#eeeeee'); 
    for w in (A,Z): w.spines[['top','right']].set_visible(False)
    fig.savefig(O+'figure1.png',dpi=150,bbox_inches='tight',facecolor='white')
if __name__=='__main__': main(); figure()
