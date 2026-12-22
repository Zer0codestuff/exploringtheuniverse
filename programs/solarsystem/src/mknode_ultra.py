"""Builds the data files and the figure of nodes/ultradense-asteroids-are-rock from the final mass solution. Run ultra.py first."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from ultra import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
O='nodes/ultradense-asteroids-are-rock/'
def main():
    T=data(); F=M.info(T); keep=sorted(a for a,v in F.items() if v[0]<1. or a in SPEC); ix={a:i for i,a in enumerate(keep)}; pr=np.array([100. if a in SPEC else 3. for a in keep])
    N=np.zeros((len(keep),)*2); b=np.zeros(len(keep)); rows=[]; ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number')
    x,e,C=M.solve(T,keep,lambda a:100. if a in SPEC else 3.)
    for t in T:
        l=[(c,ix[int(q)]) for c,q in enumerate(t[1]) if int(q) in ix]
        if not l: continue
        a=np.array([c for c,_ in l]);k=np.array([q for _,q in l]); N[np.ix_(k,k)]+=t[2][np.ix_(a,a)]; b[k]+=t[3][a]
        for body in SPEC:
            if body in t[1]:
                c=int(np.flatnonzero(t[1]==body)[0]); o=np.array([x[ix[int(q)]] if int(q) in ix else 0. for q in t[1]]); o[c]=0; g=F[body][2]*f/G/1e18; rows.append((body,int(t[0]),((t[3][c]-t[2][c]@o)/t[2][c,c]+1)*g,g/np.sqrt(t[2][c,c]),t[5][c,1],2010+t[5][c,2]/365.25))
    D=ph.D.reindex(keep).values.astype(float); eD=np.fmax(np.abs(ph.Dem.reindex(keep).values.astype(float)),np.abs(ph.Dep.reindex(keep).values.astype(float)))
    np.savez_compressed(O+'mass_equations.npz',num=np.array(keep),name=np.array([str(ph.name[a]) if a in ph.index else '' for a in keep]),N=N.astype('f8'),b=b,prior=pr,GMref=np.array([F[a][2]*f for a in keep]),D=D,eD=eD,targets=len(T))
    pd.DataFrame(rows,columns=['body','test_asteroid','mass_e18kg','error','distance_au','year']).to_csv(O+'test_asteroids.csv',index=False,float_format='%.5g')
    r=pd.read_csv('programs/solarsystem/ultradense_result.csv').set_index('num'); s=pd.read_csv('data/solarsystem/simda/cat.csv'); s['NUM']=pd.to_numeric(s.NUM,errors='coerce'); s=s[s.NUM.notna()].set_index('NUM')
    u=pd.read_csv('programs/solarsystem/ultradense_carry2012.csv').set_index('num'); lit=pd.DataFrame(dict(rho=u.rho,erho=u.erho,m=u.M_kg/1e18,em=u.eM_kg/1e18)); lit['src']='Carry 2012'
    q=s[(s.BD>8)&(s.DYN=='MBA')]
    for a in q.index:
        if int(a) not in lit.index: lit.loc[int(a)]=(q.BD[a],q['BD.E'][a],q.MASS[a]/1e18,q['M.E'][a]/1e18,'SiMDA')
    j=pd.read_csv('programs/solarsystem/ultradense_injection.csv').set_index('num').frac
    d=lit.join(r[['name','n','mass','emass','D','eD','rho','erho','top','loo_min','loo_max']],how='inner',rsuffix='_new'); d['injected_recovered']=j.reindex(d.index); d['still_in_simda']=d.index.isin(q.index.astype(int)); d['sigma_ours']=(d.m-d.mass)/d.emass; d['sigma_both']=(d.m-d.mass)/np.hypot(d.em,d.emass); d=d.sort_values('rho',ascending=False); d.index.name='num'; d.to_csv(O+'claims.csv',float_format='%.4g'); pd.set_option('display.width',250); print(d.round(3).to_string())
    B,OR,I1,I2='#257de0','#f47230','#191919','#666666'; plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':I1,'axes.labelcolor':I2,'xtick.color':I2,'ytick.color':I1,'axes.edgecolor':'#cccccc'})
    p=d[d.erho_new<4.].iloc[::-1]; fig,(A,Z)=plt.subplots(1,2,figsize=(13,.215*len(p)+2.2),gridspec_kw=dict(width_ratios=[1.35,1],wspace=.32)); y=np.arange(len(p)); A.axvspan(1,4,color='#eeeeee',lw=0); A.hlines(y,p.rho_new.clip(lower=.3),p.rho,color='#dddddd',lw=1,zorder=1)
    A.errorbar(p.rho_new.clip(lower=.3),y,xerr=[np.minimum(p.erho_new,p.rho_new.clip(lower=.3)-.25).clip(lower=0),p.erho_new],fmt='o',ms=6,color=B,lw=1.5,mec='white',mew=.8,label='This work',zorder=3); A.plot(p.rho,y,'D',ms=6,color=OR,mec='white',mew=.8,label='Published (Carry 2012, SiMDA)',zorder=3); A.set_xscale('log'); A.set_xlim(.25,130); A.set_xticks([.3,1,3,10,30,100],['0.3','1','3','10','30','100']); A.set_yticks(y,['%d %s'%(a,n) for a,n in zip(p.index,p.name)],fontsize=8.5); A.set_ylim(-.8,len(p)-.2); A.minorticks_off(); A.set_xlabel('Density (g/cm³)'); A.set_title('Published against measured density',loc='left',fontsize=11.5); A.text(2,len(p)-.55,'rock and ice-rock',ha='center',fontsize=8,color=I2,va='bottom'); A.legend(frameon=False,loc='upper left',bbox_to_anchor=(0,-.035),ncol=2,fontsize=9)
    t=pd.DataFrame(rows,columns=['b','t','m','e','d','y']); t=t[t.b==33].sort_values('e').head(10).iloc[::-1]; k=np.arange(len(t))+1; Z.errorbar(t.m,k,xerr=t.e,fmt='o',ms=6,color=B,mec='white',mew=.8,lw=1.5); Z.errorbar([d.mass[33]],[0],xerr=[d.emass[33]],fmt='s',ms=8,color=B,mec='white',lw=2); Z.axvspan(d.m[33]-d.em[33],d.m[33]+d.em[33],color=OR,alpha=.18,lw=0); Z.axvline(d.m[33],color=OR,lw=2); Z.text(d.m[33]-.95,len(t)-.2,'published\n75 g/cm³',ha='right',va='top',fontsize=9,color=I1); Z.axvline(0,color='#cccccc',lw=1,zorder=0)
    Z.set_yticks(np.r_[0,k],['all %d together'%d.n[33]]+['(%d), %.0f'%(a,q) for a,q in zip(t.t,t.y)],fontsize=9); Z.set_xlabel('Mass of (33) Polyhymnia (10¹⁸ kg)'); Z.set_title('Each asteroid that Polyhymnia deflected',loc='left',fontsize=11.5); Z.set_ylim(-.8,len(t)+.8)
    for q_ in (A,Z): q_.spines[['top','right','left']].set_visible(False); q_.tick_params(length=0)
    fig.savefig(O+'figure1.png',dpi=150,bbox_inches='tight',facecolor='white')
if __name__=='__main__': main()
