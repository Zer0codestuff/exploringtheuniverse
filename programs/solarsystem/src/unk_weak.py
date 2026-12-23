"""Short Gaia arcs (error too large for a linear ellipse): every tracklet or other Gaia mover within W days that lies on the path of one of the allowed orbits is tried as a second track; a pair counts only if it then finds a third. unk_weak.py SHIFT W"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,copy,unk_link as L,unk_fit as F,unk_orb as U,unk_itf as I; D=L.D; sh=float(sys.argv[1]); W=float(sys.argv[2]); tag=f'weak_{sh:.0f}'
o=pd.read_csv(D+'orb_type5.csv'); com={-4164632357,-4161343285,-4172281477,-4171251926}; ctl='ctl' in sys.argv; ln={r['id'] for r in json.load(open(D+'link_0.json')) if r['acc']}
if ctl:                                            # positive control: matched movers as unknowns, their ground tracklets hidden in the file (unk_poscon.py)
    import unk_poscon as PC; NM=PC.names(); hid=PC.mix(0).drop_duplicates('id').set_index('trk').des; tag='poscon_weak'; ln={r['id'] for r in json.load(open(D+'poscon_0.json')) if r['right']}
T=L.table(sh); tt=T.t0.values; U0,U1=L.uv(T.ra0.values,T.dec0.values),L.uv(T.ra1.values,T.dec1.values); R=[]; ntry=0
gt=pd.read_parquet(D+'type5.parquet',columns=['source_id','epoch','x_gaia','y_gaia','z_gaia']); gt=gt[gt.source_id.isin(T.tid[T.st=='258'])]
def gpos(k,end):
    out=np.zeros((len(k),3))
    for h in np.flatnonzero(T.st.values[k]=='258'):
        z=gt[gt.source_id==T.tid.values[k[h]]]; t=(T.t1 if end else T.t0).values[k[h]]-sh; j=np.abs(z.epoch.values-t).argmin(); out[h]=z[['x_gaia','y_gaia','z_gaia']].values[j]/L.E.K-L.Q.planets(t)[3]
    return out
for sid in [x for x in o[o.id!='-' if ctl else o.id=='-'].sort_values('span',ascending=False).source_id if x not in com and x not in ln and (not ctl or x in NM)]:
    g=F.load([sid]); G=g.g_mag.mean(); Y,te,kind,ns=I.samples(g); a=U.elem(Y); ok=(a.a>.6)&(a.a<6)&(a.e<.9); Y=Y[ok.values]
    if len(Y)<3: print(sid,'few orbits',flush=True); continue
    tb=float(L.E.tcb2tdb(np.array([te]))[0]); P=L.Q.planets(tb); vs=L.Q.planets(tb+.5)[0]-L.Q.planets(tb-.5)[0]; YB=Y+np.r_[P[0],vs]; c=L.uv(g.ra.values[:1],g.dec.values[:1])[0]; k=np.arange(*np.searchsorted(tt,[te-W,te+W])); k=k[(U0[k]@c)>np.cos(np.radians(1+1.*W))]; mg=T.mag.values[k]; k=k[(np.isnan(mg)|(mg<22.3))&(T.tid.values[k]!=sid)]
    if np.isfinite(G): mg=T.mag.values[k]; k=k[np.isnan(mg)|(np.abs(mg-G)<1.3)]
    n0=0; hits=[]
    if len(k):
        tm=T.t0.values[k]; ob=np.array([L.Q.planets(x)[3] for x in tm])+L.Q.topo(T.st.values[k].tolist(),tm)+gpos(k,0); t1=T.t1.values[k]; o1=np.array([L.Q.planets(x)[3] for x in t1])+L.Q.topo(T.st.values[k].tolist(),t1)+gpos(k,1); hp=U.pred(Y,tm,tb,ob-np.array([L.Q.planets(x)[0] for x in tm])); hq=U.pred(Y,t1,tb,o1-np.array([L.Q.planets(x)[0] for x in t1])); dd=np.linalg.norm(hp-U0[k],axis=2)*L.AS; rt=np.linalg.norm((hq-hp)-(U1[k]-U0[k]),axis=2)*L.AS; 
        for q in range(len(k)):
            e=np.linalg.norm(hp[:,q]-hp[dd[:,q].argmin(),q],axis=1)*L.AS; j=dd[:,q].argmin(); near=np.sort(e)[1:4].max()    # distance to the neighbouring orbits of the grid
            if dd[j,q]<1.5*near+30 and rt[j,q]<3+.2*np.linalg.norm(U1[k[q]]-U0[k[q]])*L.AS: hits.append((k[q],j,dd[j,q]))
    base=L.Set().gaia([sid])
    for q,j,d0 in hits:
        r=T.iloc[q]; S=copy.deepcopy(base); 
        if r.st=='258': S.gaia([int(r.tid)])
        else: S.ground(int(r.tid),shift=sh)
        n0+=1
        try: z=L.solve(S,YB[j],tb,it=15)
        except Exception: continue
        m=len(S.t[-1]); e=L.elems(z).iloc[0]; b=getattr(base,'c2',None)
        if b is None:
            try: b=min(L.solve(base,YB[j2],tb)['chi2'] for j2 in (0,len(YB)//2,j)); base.c2=b
            except Exception: b=z['dof']
        if z['chi2']-b>(5*m if r.st!='258' else 4*m) or not(.5<e.a<6) or e.e>.92: continue
        try: s,acc=L.grow([sid],shift=sh,verb=False,maxsig=400.,WW=(10,20,40,80,160,400,1000,2500),init=(S,z,{sid,r.tid},[(r.trk,r.st,r.t0-sh,0.,0.,-1.,-1.,0.,r.mag)]))
        except Exception as ex: continue
        if len(acc)>1: print(sid,'SEED',r.trk,r.st,'->',len(acc),[f'{x[0]}:{x[1]} {x[2]-tb:.0f}d {x[3]:.1f},{x[4]:.1f} ({x[5]:.1f}x{x[6]:.1f})' for x in acc],L.show(s),flush=True); R.append(dict(id=int(sid),acc=[[*map(lambda v:v if isinstance(v,str) else float(v),x)] for x in acc],chi2=float(s['chi2']),dof=int(s['dof']),el=L.elems(s).iloc[0].astype(float).to_dict(),y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),arc=float(np.ptp(s['t'])))); json.dump(R,open(D+tag+'.json','w'))
        elif len(acc)==1: R.append(dict(id=int(sid),pair=str(r.trk)+':'+r.st,chi2=float(z['chi2']-b),a=float(e.a),e=float(e.e),i=float(e.i)))
    ntry+=n0; 
    if ctl:
        z=[x for x in R if x['id']==sid and 'acc' in x]; b=max(z,key=lambda x:len(x['acc'])) if z else None; tru=[(NM.get(int(q[0])) if q[1]=='258' else hid.get(q[0]))==NM[sid] for q in b['acc']] if b else []; print('CTL',sid,NM[sid],'best link',len(tru),'right',sum(tru),flush=True)
    print(sid,kind,'orbits',len(Y),'near',len(k),'tried',n0,'pairs',sum(1 for x in R if x['id']==sid),flush=True)
json.dump(R,open(D+tag+'.json','w')); print('done tried',ntry,'results',len(R),'with third',sum('acc' in x for x in R))
