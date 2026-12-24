"""The main-belt asteroids that fail the quality cuts of the hidden-comet census but have |A2| above 6.5 sigma: leave out each Gaia visit, pairs of visits, stations, years; ground alone; residuals per visit; double-star like scatter inside a visit. -> programs/solarsystem/data/comet_five.csv"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J,numpy as np,pandas as pd,itertools; from vet import find; from autovet import variants; K=1.063
LIM=float(sys.argv[1]) if len(sys.argv)>1 else 6.5
c=pd.read_csv('nodes/no-hidden-comets-in-main-belt/census.csv.gz'); m=c[c.main_belt==1]; bad=m[m.good==0]; z=(bad.A2/bad.eA2/K); five=bad[(z.abs()>LIM)&((LIM==6.5)|(z.abs()<6.5))]; OUT=[]
if __name__=='__main__':
    print('main belt rows',len(m),'fail',len(bad),'above 6.5:',five.num.tolist()); print('fail reasons: transits<12',(bad.gaia_transits<12).sum(),'ground<25',(bad.ground_points<25).sum(),'noise>=3',(bad.gaia_noise>=3).sum(),'none of these',((bad.gaia_transits>=12)&(bad.ground_points>=25)&(bad.gaia_noise<3)).sum()); print('fail beyond 2.82 au',(bad.a>2.82).sum(),'of',(m.a>2.82).sum(),'| flipped data above 6.5 among the failing',(bad.null_A2.abs()>6.5).sum(),'above 4.5',(bad.null_A2.abs()>4.5).sum(),'real above 4.5',(z.abs()>4.5).sum())
    for n in [401878]+five.num.tolist():
        w=find(n); J.JD=w[0]; B=J.Bin(w[1]); d=B.get(w[2]); del B; p=J.fit(d); f=p.f; A=p.Ang[:,1:2]; a=lambda q:(lambda r:(r[0][-1],r[1][-1],r[0][-1]/r[1][-1]/K))(q.solve(q.Ang[:,1:2])); s0=a(p); t=d['geo'][:,0]; v=np.r_[0,np.cumsum(np.diff(t)>1.5)]; R=[]
        print(f"\n=== ({n}) a {d['rec'][4]:.3f} noise factor {f:.2f} Gaia transits used {p.tk.sum()} of {len(p.tk)} in {v.max()+1} visits, ground {p.gk.sum()} of {len(p.gk)}, A2 {s0[0]:.2f}+-{s0[1]:.2f} ({s0[2]:.1f} sigma)")
        for lab,kw in variants(d,p):
            try: q=J.Prob(d,**kw); q.scale_gaia(f); x=a(q); q2=J.Prob(d,**kw); g=np.abs(q2.raw(q2.solve()[0])[:q2.nG]/d['sg'][q2.k]) if q2.nG else np.array([1.]); ff=max(1.,1.4826*np.median(g)); q2.scale_gaia(ff); y=a(q2); R.append((lab,*x,ff,y[2]))
            except Exception as e: pass
        R=pd.DataFrame(R,columns=['left_out','A2','eA2','z','f_new','z_new']); s=np.sign(s0[2]); R['zs']=R.z*s; R=R.sort_values('zs'); print(R.head(5).round(2).to_string(index=False)); vi=R[R.left_out.str.startswith('visit')]; OUT.append(dict(num=n,z=s0[2],worst=R.iloc[0].z,by=R.iloc[0].left_out,worst_visit=vi.iloc[0].z if len(vi) else np.nan,by_visit=vi.iloc[0].left_out if len(vi) else ''))
        # two visits out
        if v.max()<40:
            P=[]
            for i,j in itertools.combinations(range(v.max()+1),2):
                try: q=J.Prob(d,gkeep=p.gk,trkeep=p.tk&(v!=i)&(v!=j)); q.scale_gaia(f); P.append((a(q)[2]*s,2010+t[v==i][0]/365.25,2010+t[v==j][0]/365.25))
                except Exception: pass
            P.sort(); print('  two visits out, lowest:',[tuple(np.round(x,2)) for x in P[:3]]); OUT[-1]['worst_two']=P[0][0]*s
        q=J.Prob(d,gkeep=p.gk,trkeep=p.tk,gaia=False); x=a(q); print('  ground alone A2 %.1f+-%.1f (%.1f)'%x); OUT[-1].update(ground_A2=x[0],ground_e=x[1])
        # residuals without A2
        co=p.solve()[0]; r=p.raw(co)[:p.nG]/1.; k=p.k; k=np.flatnonzero(k) if k.dtype==bool else k; e=d['sg'][k]; print('  visit: n, mean residual (mas), scatter in the visit, single-transit error')
        for u in np.unique(v[k]): b=v[k]==u; print('   %.3f %d %8.2f %6.2f %5.2f'%(2010+t[k][b][0]/365.25,b.sum(),r[b].mean(),r[b].std(),np.median(e[b])),end=';')
        dr=np.flatnonzero(~p.tk); print('\n  dropped transits',np.round(2010+t[dr]/365.25,3).tolist(),flush=True)
    pd.DataFrame(OUT).to_csv('programs/solarsystem/data/comet_five%s.csv'%("" if LIM==6.5 else "_next"),index=False,float_format='%.4g'); print(pd.DataFrame(OUT).round(2).to_string())
