"""Orbit from Gaia, TESS and SkyMapper together. unk_neojoint.py START.json OUT.json [notess]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess2 as T2,unk_neopred as P,unk_neoztf as N; D=N.D
def add(S,t,o,ra,de,pa,ea,ec,lab): a,d=np.radians(ra),np.radians(de); E=np.c_[-np.sin(a),np.cos(a),0*a]; M=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; c,s=np.cos(pa)[:,None],np.sin(pa)[:,None]; S.add(t,o,L.uv(ra,de),E*s+M*c,E*c-M*s,ea,ec,lab)
def build(R,M,gaia=True,Z=None):
    S=L.Set(); S.gaia([-4157684062]) if gaia else None; tp=T2.tess()
    if R is not None: add(S,R.t.values,tp(R.t.values),R.ra.values,R.dec.values,R.pa.values,R.ea.values,R.err.values,[f'T{x:.2f}' for x in R.day])
    if M is not None: o=np.array([L.Q.planets(x)[3] for x in M.t])+L.Q.topo(['Q55']*len(M),M.t.values); add(S,M.t.values,o,M.ra.values,M.dec.values,np.zeros(len(M))+np.pi/2,np.maximum(M.ex.values,.12),np.maximum(M.ey.values,.12),['S'+b for b in M.band])
    if Z is not None: o=np.array([L.Q.planets(x)[3] for x in Z.t])+L.Q.topo(['I41']*len(Z),Z.t.values); add(S,Z.t.values,o,Z.ra.values,Z.dec.values,np.zeros(len(Z))+np.pi/2,Z.ex.values,Z.ey.values,['Z'+b for b in Z.band])
    return S
if __name__=='__main__':
    s0=P.load(sys.argv[1]); R=pd.read_csv(D+'best7.csv'); M=pd.read_csv(D+'arch/sm_pos.csv'); tz=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(7); tz=tz.jd.values+15/86400-N.JD+N.TT; p0=N.place(s0,tz)
    Zt=pd.read_csv(D+'arch/ztf_pos.csv'); Zt=Zt[Zt.sn>4]
    for lab,r,m,g,zt in (('Gaia+TESS',R,None,True,None),('Gaia+SkyMapper',None,M,True,None),('Gaia+TESS+SkyMapper',R,M,True,None),('all four',R,M,True,Zt))[:3 if len(sys.argv)>3 else 4]:
        s=L.solve(build(r,m,g,zt),s0['y'],s0['t0'],it=40); p=N.place(s,tz); n=len(s['t']); z=s['res']; l=np.array([str(x)[0] for x in s['lab']]); print(lab,L.show(s),'| chi2 by set',{k:round(float((z[:n][l==k]**2).sum()+(z[n:][l==k]**2).sum()),1) for k in 'GTSZ' if (l==k).any()}); print('   ZTF place moved',[(round(float(a)),round(float(b))) for a,b in zip((p[0]-p0[0])*np.cos(np.radians(p0[1]))*3600,(p[1]-p0[1])*3600)],'sigma',np.round([np.linalg.eigvalsh(c)[1]**.5 for c in p[2]],1))
    json.dump(dict(y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof']),open(sys.argv[2],'w')); print(P.N.full(s)); print('residuals of the pictures',[(b,round(float(u),1),round(float(v),1)) for b,u,v in zip(np.array(s['lab'])[l!='G'],z[:n][l!='G'],z[n:][l!='G']) if b[0] in 'SZ'])
