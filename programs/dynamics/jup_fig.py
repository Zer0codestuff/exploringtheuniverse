"""Goal J figure: light bending in rings around each planet against general relativity (opened data, frozen model with one factor per ring) -> rings.csv, figure1.png"""
import sys,os;sys.path[:0]=['programs/dynamics'];from jup_real import *;from jup_final import cols
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
O='nodes/jupiter-saturn-bend-starlight/';ED=np.array([45,65,95,150,250,450,900,1800,3600]);AMP=dict(jupiter=322.,saturn=49.6)
if not os.path.exists(O+'rings.csv') or '--new' in sys.argv:
    d=load();sec=json.load(open(D+'secret.json'));o=[]
    for p,g in d.groupby('planet'):
        g=g[g.ac.abs()>30].sort_values(['pas','jd']);k=sec[p];g['y']-=k[0]*g.main+k[1]*g.quad+k[2]*g.inst;C=cols(g);b=g.b.values;A=np.median(np.hypot(g.main,0)/np.abs(g['al']/g.b)*g.b)
        x,f,e,_=fit(g,[C[0]*((b>=u)&(b<v)) for u,v in zip(ED[:-1],ED[1:])]+C[1:],bmin=45)
        for i,(u,v) in enumerate(zip(ED[:-1],ED[1:])):j=(b>=u)&(b<v);c=np.exp(np.log(b[j]).mean());o.append(dict(planet=p,b_from=u,b_to=v,b_mean=round(c,1),transits=int(j.sum()),bending_mas=round(A/c,4),ratio=round(1+x[i],4),error=round(e[i],4)))
    pd.DataFrame(o).to_csv(O+'rings.csv',index=False)
r=pd.read_csv(O+'rings.csv');print(r.to_string());col=dict(jupiter='#2a78d6',saturn='#eb6834')
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8a8984','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e'})
fig,ax=plt.subplots(1,2,figsize=(12,4.8),facecolor='#fcfcfb');fig.subplots_adjust(wspace=.24,left=.07,right=.98,bottom=.14,top=.88)
for a in ax:a.set_facecolor('#fcfcfb');a.grid(color='#e6e5e1',lw=.8);a.set_axisbelow(True);a.set_xscale('log');a.set_xticks([60,180,600,1800,3600]);a.set_xticklabels(["1'","3'","10'","30'","60'"]);a.set_xlabel('distance of the star from the planet on the sky (arcmin)');a.minorticks_off()
for p,g in r.groupby('planet'):
    m=g.bending_mas*g.ratio;x=np.array([40,4000.]);k=(g.bending_mas*g.b_mean).mean();ax[0].plot(x,k/x,color=col[p],lw=2,alpha=.45);ax[0].errorbar(g.b_mean,m,g.bending_mas*g.error,fmt='o',ms=7,color=col[p],mec='#fcfcfb',mew=1.5,ecolor=col[p]);ax[0].annotate(p.capitalize(),(g.b_mean.iloc[3],m.iloc[3]),xytext=(10,8),textcoords='offset points',color='#0b0b0b')
    s={'jupiter':.96,'saturn':1.04}[p];ax[1].errorbar(g.b_mean*s,g.ratio,g.error,fmt='o',ms=7,color=col[p],mec='#fcfcfb',mew=1.5,ecolor=col[p],label=p.capitalize(),capsize=0)
ax[0].set_yscale('log');ax[0].set_ylabel('bending of the light (milli-arcsec)');ax[0].set_title('Bending against distance; lines: Einstein',loc='left',fontsize=12)
ax[1].axhline(1,color='#52514e',lw=1.2);ax[1].set_ylabel('measured / general relativity');ax[1].set_title('The same, divided by the prediction',loc='left',fontsize=12);ax[1].legend(frameon=False,loc='upper left');ax[1].set_ylim(.95,1.05)
fig.savefig(O+'figure1.png',dpi=170)
