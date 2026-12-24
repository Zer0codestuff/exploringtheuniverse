"""Longer arcs for linked objects: wide error ellipses, a candidate counts only if the improved orbit then finds another tracklet inside a narrow ellipse. unk_deep.py SHIFT GROUP.. ; GROUP = GaiaID[,GaiaID][+trk:st+trk:st..]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import os,numpy as np,pandas as pd,json,copy,unk_link as L; D=L.D
def near(s,r):
    t=np.array([r.t0]); o=np.array([L.Q.planets(r.t0)[3]])+L.Q.topo([r.st],t); c,J,_=L.predict(s,t,o); u=L.uv(np.array([r.ra0]),np.array([r.dec0])); return float(np.linalg.norm(u-c))
def base(grp,T0):
    q=grp.split('+'); ids=[int(x) for x in q[0].split(',')]; S=L.Set().gaia(ids[:1]); wf=[D+f'wide_0_{-i}.json' for i in ids if os.path.exists(D+f'wide_0_{-i}.json')]
    if wf:                                                                     # start from the orbit of the wide net
        w=json.load(open(wf[0])); y,t0=np.array(w['y']),w['t0']; used=set(ids); [S.gaia([i]) for i in ids[1:]]; f0=dict(y=y,t0=t0,C=np.array(w['C']))
        for x in q[1:]: r=pick(f0,T0,x); S.ground(int(r.tid)); used.add(r.tid)
        return ids,S,L.solve(S,y,t0,it=25),used
    y,t0=L.start(ids[:1]); used={ids[0]}; s=L.solve(S,y,t0)
    for i in ids[1:]: S.gaia([i]); used.add(i); s=L.solve(S,s['y'],t0)
    for x in q[1:]:
        k,st=x.split(':'); z=T0[(T0.trk==k)&(T0.st==st)]; r=min((z.iloc[h] for h in range(len(z))),key=lambda r:near(s,r)); S.ground(int(r.tid)); used.add(r.tid); s=L.solve(S,s['y'],t0)
    return ids,S,s,used
def deep(grp,shift,ms=7200.,WW=(60,150,400,700,1100,2000,4000)):
    T0=L.table(0.); T=L.table(shift); ids,S,s,used=base(grp,T0); print(grp,'|',L.show(s),flush=True); tried=set(); best=None
    for W in WW:
        k=L.cand(s,T,W,used,ms); k=k[~k.tid.isin(tried)&(k.st!='258')] if len(k) else k; g=[]
        for _,r in k.iterrows():
            tried.add(r.tid); S2=copy.deepcopy(S); S2.ground(int(r.tid),shift=shift)
            try: z=L.solve(S2,s['y'],s['t0'])
            except Exception: continue
            m=len(S2.t[-1])
            if z['chi2']-s['chi2']>5*m: continue
            try: f,acc=L.grow(ids,shift=shift,verb=False,maxsig=60.,WW=(20,60,200,500,1200,2500,4500),init=(S2,z,used|{r.tid},[(r.trk,r.st,r.t0-shift,r.dx,r.dy,r.smaj,r.smin,r.x2,r.mag)]))
            except Exception: continue
            g.append((len(acc),acc,f))
        ex=[x for x in g if x[0]>1]; print('  window %d d: tried %d, joint fits %d, with a further tracklet %d'%(W,len(k),len(g),len(ex)),flush=True)
        for n,acc,f in sorted(ex,key=lambda x:-x[0])[:4]: print('   ',n,[f'{x[0]}:{x[1]} {x[2]-s["t0"]:.0f}d {x[3]:.1f},{x[4]:.1f} ({x[5]:.1f}x{x[6]:.1f}) {x[8]:.1f}' for x in acc],L.show(f),flush=True)
        if ex and shift==0:
            n,acc,f=max(ex,key=lambda x:x[0]); return dict(grp=grp,acc=[[*map(lambda v:v if isinstance(v,str) else float(v),x)] for x in acc],chi2=float(f['chi2']),dof=int(f['dof']),y=f['y'].tolist(),t0=f['t0'],C=f['C'].tolist(),arc=float(np.ptp(f['t'])))
def final(name,grp):
    T0=L.table(0.); ids,S,s,used=base(grp,T0); s=L.solve(S,s['y'],s['t0'],it=20); print(name,L.show(s),flush=True); r=s['res']; n=len(s['t']); lab=s['lab']; g=np.array([x[0]=='G' and ':' not in x for x in lab]); R=[]
    print('   Gaia rms along %.1f mas; '%(1e3*np.sqrt(np.mean((r[:n]*s['sp'][:n])[g]**2))),'  '.join('%s %.0f rms %.2f'%(k,np.mean(s['t'][lab==k])-s['t0'],np.sqrt(np.mean(np.r_[(r[:n]*s['sp'][:n])[lab==k]**2,(r[n:]*s['sp'][n:])[lab==k]**2]))) for k in dict.fromkeys(lab[~g])),flush=True)
    return dict(id=name,grp=grp,acc=[x for x in grp.split('+')[1:]],chi2=float(s['chi2']),dof=int(s['dof']),y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),arc=float(np.ptp(s['t'])))
def pick(s,T0,x): k,st=x.split(':'); z=T0[(T0.trk==k)&(T0.st==st)]; return min((z.iloc[h] for h in range(len(z))),key=lambda r:near(s,r))
def loo():
    T0=L.table(0.); R=[]; FN={x['id']:x for x in json.load(open(D+'objects.json'))}
    for n,g in dict(l.split() for l in open(D+'objects.txt')).items():
        q=g.split('+')
        for x in q[1:]:
            rest='+'.join([q[0]]+[y for y in q[1:] if y!=x])
            try:
                S=L.Set(); ids=[int(v) for v in q[0].split(',')]; [S.gaia([v]) for v in ids]; f=FN[n]; f=dict(f,y=np.array(f['y'])); [S.ground(int(pick(f,T0,y).tid)) for y in q[1:] if y!=x]; s=L.solve(S,f['y'],f['t0'],it=20); k,st=x.split(':'); z=T0[(T0.trk==k)&(T0.st==st)]; r=min((z.iloc[h] for h in range(len(z))),key=lambda r:near(s,r)); g_=L.itfobs(int(r.tid)); t=g_.t.values; o=np.array([L.Q.planets(v)[3] for v in t])+L.Q.topo(g_.st.tolist(),t); c,J,_=L.predict(s,t,o); u=L.uv(g_.ra.values,g_.dec.values); e1=np.cross([0,0,1.],c[0]); e1/=np.linalg.norm(e1); B=np.r_[[e1],[np.cross(c[0],e1)]]; d=(B@(u-c).T).mean(1)*L.AS; A=B@J.mean(0).T*L.AS; V=A@s['C']@A.T; w,E_=np.linalg.eigh(V); p=E_.T@d; o_=dict(obj=n,trk=x,dt=float(t.mean()-s['t0']),n=len(t),along=float(p[1]),across=float(p[0]),smaj=float(np.sqrt(w[1])),smin=float(np.sqrt(max(w[0],0))),chi2=float(d@np.linalg.solve(V+np.eye(2)*(.2**2+.25/len(t)),d)))
            except Exception as ex: o_=dict(obj=n,trk=x,fail=repr(ex)[:80])
            R.append(o_); print(o_,flush=True); pd.DataFrame(R).to_csv(D+'loo.csv',index=False)
if __name__=='__main__' and sys.argv[1]=='loo': loo(); sys.exit()
if __name__=='__main__' and sys.argv[1]=='final':
    G=dict(l.split() for l in open(D+'objects.txt')); json.dump([final(k,v) for k,v in G.items()],open(D+'objects.json','w')); sys.exit()
if __name__=='__main__':
    sh=float(sys.argv[1]); R=[r for r in (deep(g,sh) for g in sys.argv[2:]) if r]; json.dump(R,open(D+f'deep_{sh:.0f}.json','w'))
